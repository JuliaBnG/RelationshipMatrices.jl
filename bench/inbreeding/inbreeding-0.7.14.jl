# The by-sire engine of RelationshipMatrices 0.7.14 (src/inbreeding.jl at
# 1f0d37e), kept for hybrid.jl; loaded into a module of its own there.

# Diagonal of A (1 + F) by sire, combining Colleau's (2002) indirect method
# (as modified by Sargolzaei, Iwaisaki and Colleau, 2005: one sire at a time)
# with the ancestor tracing of Meuwissen and Luo (1992).
#
# With A = L D L' (L lower unit triangular, D the Mendelian sampling
# variances), an offspring of s and d has F = A[s, d] / 2 and
# A[s, d] = Σ_j L[s, j] D[j] L[d, j]. The animals are processed in blocks of
# equal pedigree depth, so that the D of every ancestor is known; within a
# block the offspring are grouped by sire, and each sire needs
# A[s, d] for its distinct mates d only. For a sire:
#
#   backward  q = L[s, :] on the ancestors of s, by a heap trace from s
#             (cost ~ a log a for a ancestors) or by a contiguous scan of
#             lomin[s]:s (cost ~ s - lomin[s]), whichever is estimated
#             cheaper;
#   forward   either w = L (D q) over lo:hi, from the oldest ancestor of s to
#             the last mate (Colleau; cost ~ hi - lo), giving A[s, d] = w[d]
#             for every mate at once; or, per mate, a heap trace of d and
#             A[s, d] = Σ_j L[d, j] D[j] q[j] (cost ~ a_d log a_d per mate).
#
# The costs use two O(N) quantities: lomin[i], the smallest index among i and
# its ancestors (exact), and na[i] = min(na[sire] + na[dam] + 1, i - lomin + 1),
# an estimate of the number of ancestors of i (itself included; exact when
# no ancestor is reached twice, otherwise capped by the index range). κ
# weighs one heap step against one step of a contiguous loop.
#
# Each sire's sums are formed in a fixed order whichever thread computes
# them, so the result does not depend on the number of threads.

const _INB_KAPPA = 4.0
# Work arrays per thread take about 25 bytes per animal; their total is
# capped at this many bytes by using fewer threads on very large pedigrees.
const _INB_MAXWORK = 2^31

struct _InbWork
    q::Vector{Float64}       # L[s, :] of the current sire
    w::Vector{Float64}       # forward pass
    L::Vector{Float64}       # L[d, :] of the current mate
    queued::BitVector
    heap::Vector{Int32}
    anc::Vector{Int32}
end
_InbWork(n) = _InbWork(zeros(n), zeros(n), zeros(n), falses(n), Int32[], Int32[])

# Heap trace from x: v[j] = L[x, j] for x and its ancestors, which are listed
# in wk.anc from the youngest to the oldest.
function _inb_trace!(v, wk::_InbWork, x, sire, dam)
    queued, heap, anc = wk.queued, wk.heap, wk.anc
    empty!(anc)
    @inbounds v[x] = 1.0
    _heap_push!(heap, Int32(x))
    @inbounds queued[x] = true
    @inbounds while !isempty(heap)
        j = _heap_pop!(heap)
        queued[j] = false
        push!(anc, j)
        r = v[j]
        for p in (sire[j], dam[j])
            p > 0 || continue
            v[p] += 0.5r
            if !queued[p]
                queued[p] = true
                _heap_push!(heap, p)
            end
        end
    end
    return anc
end

_inb_hcost(a) = _INB_KAPPA * a * log2(a + 2)

# out[k] = A[s, mates[k]] (mates sorted and unique).
function _inb_sire!(out, wk::_InbWork, s::Int, mates, sire, dam, D, lomin, na)
    q, w, L = wk.q, wk.w, wk.L
    if _inb_hcost(na[s]) < s - lomin[s] + 1
        anc = _inb_trace!(q, wk, s, sire, dam)
        lo = Int(anc[end])
    else
        lo = Int(lomin[s])
        @inbounds q[s] = 1.0
        @inbounds for j = s:-1:lo
            qj = q[j]
            qj == 0.0 && continue
            p = sire[j]; p > 0 && (q[p] += 0.5qj)
            p = dam[j];  p > 0 && (q[p] += 0.5qj)
        end
    end
    hi = Int(mates[end])
    per_mate = 0.0
    @inbounds for d in mates
        per_mate += _inb_hcost(na[d])
    end
    if hi - lo + 1 <= per_mate
        @inbounds for k = lo:hi
            uk = k <= s ? D[k] * q[k] : 0.0
            ps, pd = sire[k], dam[k]
            w[k] = uk + 0.5 * ((ps >= lo ? w[ps] : 0.0) + (pd >= lo ? w[pd] : 0.0))
        end
        @inbounds for k in eachindex(mates)
            out[k] = w[mates[k]]
        end
        @inbounds fill!(view(w, lo:hi), 0.0)
    else
        @inbounds for k in eachindex(mates)
            anc_d = _inb_trace!(L, wk, Int(mates[k]), sire, dam)
            acc = 0.0
            for j in anc_d
                acc += L[j] * D[j] * q[j]
                L[j] = 0.0
            end
            out[k] = acc
        end
    end
    @inbounds fill!(view(q, lo:s), 0.0)
    return out
end

# 1 + F for animals 1:N (parents before offspring, 0 unknown).
function _inbreeding_by_sire(sire0::AbstractVector{<:Integer}, dam0::AbstractVector{<:Integer}, N::Int)
    sire = Vector{Int32}(undef, N)
    dam = Vector{Int32}(undef, N)
    @inbounds for i = 1:N
        sire[i] = sire0[i]
        dam[i] = dam0[i]
    end
    K = ones(Float64, N)
    D = zeros(Float64, N)
    N == 0 && return K

    # depth, oldest ancestor and estimated ancestor count
    depth = Vector{Int32}(undef, N)
    lomin = Vector{Int32}(undef, N)
    na = Vector{Float64}(undef, N)
    @inbounds for i = 1:N
        s, d = sire[i], dam[i]
        g = Int32(1); l = Int32(i); c = 1.0
        if s > 0
            g = max(g, depth[s] + Int32(1)); l = min(l, lomin[s]); c += na[s]
        end
        if d > 0
            g = max(g, depth[d] + Int32(1)); l = min(l, lomin[d]); c += na[d]
        end
        depth[i] = g; lomin[i] = l; na[i] = min(c, Float64(i - l + 1))
    end

    # animals by depth; within a depth, those with both parents by (sire, dam)
    order = sortperm(depth; alg = Base.Sort.DEFAULT_STABLE)
    nt = clamp(fld(_INB_MAXWORK, 25 * N), 1, Threads.nthreads())
    works = Vector{_InbWork}(undef, nt)
    bufs = [Float64[] for _ = 1:nt]
    ids = Int32[]
    gs = Int[]                        # start of each sire group in ids
    a = 1
    @inbounds while a <= N
        b = a
        while b < N && depth[order[b+1]] == depth[order[a]]
            b += 1
        end
        empty!(ids)
        for k = a:b
            i = order[k]
            (sire[i] > 0 && dam[i] > 0) && push!(ids, Int32(i))
        end
        sort!(ids; by = i -> (sire[i], dam[i]))
        empty!(gs)
        for k in eachindex(ids)
            (k == 1 || sire[ids[k]] != sire[ids[k-1]]) && push!(gs, k)
        end
        push!(gs, length(ids) + 1)
        ng = length(gs) - 1
        function run_groups(t, range)
            isassigned(works, t) || (works[t] = _InbWork(N))
            wk, buf = works[t], bufs[t]
            mates = Int32[]
            for g in range
                lo_g, hi_g = gs[g], gs[g+1] - 1
                s = Int(sire[ids[lo_g]])
                empty!(mates)
                for k = lo_g:hi_g
                    d = dam[ids[k]]
                    (isempty(mates) || mates[end] != d) && push!(mates, d)
                end
                resize!(buf, length(mates))
                _inb_sire!(buf, wk, s, mates, sire, dam, D, lomin, na)
                m = 1
                for k = lo_g:hi_g
                    i = ids[k]
                    while mates[m] != dam[i]
                        m += 1
                    end
                    K[i] = 1.0 + 0.5 * buf[m]
                end
            end
        end
        if nt > 1 && ng >= 2nt
            @sync for t = 1:nt
                Threads.@spawn run_groups(t, t:nt:ng)
            end
        elseif ng > 0
            run_groups(1, 1:ng)
        end
        for k = a:b                   # Mendelian sampling variances of this depth
            i = order[k]
            s, d = sire[i], dam[i]
            D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))
        end
        a = b + 1
    end
    return K
end
