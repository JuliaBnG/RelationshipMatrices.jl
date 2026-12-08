# Diagonal of A (1 + F) by sire, combining Colleau's (2002) indirect method
# (as modified by Sargolzaei, Iwaisaki and Colleau, 2005: one sire at a time)
# with the ancestor tracing of Meuwissen and Luo (1992) and the memoised
# forward recursion of Huang et al. (2026).
#
# With A = L D L' (L lower unit triangular, D the Mendelian sampling
# variances), an offspring of s and d has F = A[s, d] / 2 and
# A[s, d] = Σ_j L[s, j] D[j] L[d, j]. The animals are processed in blocks of
# equal pedigree depth, so that the D of every ancestor is known; within a
# block the offspring are grouped by sire, and each sire needs
# A[s, d] for its distinct mates d only. For a sire:
#
#   backward  q = L[s, :] on the ancestors of s, by a heap trace from s for
#             as long as its cost (κ log2 of the heap size per step) stays
#             below the rows a scan would still visit; then by a
#             contiguous scan down to lomin[s], continuing where the heap
#             stopped (every animal above the heap's top is done);
#   forward   either the memoised recursion of Huang et al. (2026, Genet Sel
#             Evol 58), y[n] = A[n, s] = (y[sire n] + y[dam n]) / 2 + D[n] q[n],
#             evaluated only at the mates and their ancestors and shared by
#             all mates of s; y[n] = 0 without evaluation when n is older
#             than the oldest ancestor of s, or when all ancestors of n are
#             younger than s. Or w = L (D q) over lo:hi, from the oldest
#             ancestor of s to the last mate (Colleau; cost ~ hi - lo), giving
#             A[s, d] = w[d] for every mate at once.
#
# The recursion has a budget of (hi - lo + 1) / κ_rec evaluations. It is used
# outright when Σ na[d] over the mates fits the budget (na is an upper bound
# on the ancestors, so it cannot run out). Otherwise it is tried, and
# abandoned for the scan when it runs out, only if at most half of the
# previous depth block's tries ran out (and by every 16th sire group, to
# notice a change). On deep pedigrees where most males are sires such tries
# mostly fail and stop; on real pedigrees with many sires of few mates they
# mostly fit. These choices depend only on the pedigree, not on the threads.
#
# lomin[i] is the smallest index among i and its ancestors (exact), and
# na[i] = min(na[sire] + na[dam] + 1, i - lomin + 1) an upper bound on the
# number of ancestors of i (itself included).
#
# Each sire's sums are formed in a fixed order whichever thread computes
# them, so the result does not depend on the number of threads.

const _INB_KAPPA = 4.0
# Cost of one step of the memoised recursion, in steps of a contiguous loop.
const _INB_KAPPA_REC = 8.0
# A sire whose recursion is not guaranteed to fit its budget tries it only if
# at most this share of the previous depth block's tries ran out of budget;
# otherwise only every _INB_PROBE-th sire group tries (to notice a change).
const _INB_FAILMAX = 0.5
const _INB_PROBE = 16
# Work arrays per thread take about 17 bytes per animal; their total is
# capped at this many bytes by using fewer threads on very large pedigrees.
const _INB_MAXWORK = 2^31

struct _InbWork
    q::Vector{Float64}       # L[s, :] of the current sire
    w::Vector{Float64}       # forward pass
    queued::BitVector
    heap::Vector{Int32}
    anc::Vector{Int32}
    done::BitVector          # memoised y = w in the recursion
    touched::Vector{Int32}
end
_InbWork(n) = _InbWork(zeros(n), zeros(n), falses(n), Int32[], Int32[], falses(n), Int32[])

# y[n] = A[n, s] by the memoised recursion; returns NaN once the budget of
# evaluations is spent (the caller then clears wk.touched and scans).
function _inb_rec!(wk::_InbWork, n::Int, s::Int, lo::Int, sire, dam, D, lomin, budget::Int)
    (n < lo || lomin[n] > s) && return 0.0
    @inbounds wk.done[n] && return wk.w[n]
    length(wk.touched) >= budget && return NaN
    @inbounds begin
        ps, pd = Int(sire[n]), Int(dam[n])
        ys = ps > 0 ? _inb_rec!(wk, ps, s, lo, sire, dam, D, lomin, budget) : 0.0
        isnan(ys) && return ys
        yd = pd > 0 ? _inb_rec!(wk, pd, s, lo, sire, dam, D, lomin, budget) : 0.0
        isnan(yd) && return yd
        y = 0.5 * (ys + yd) + (n <= s ? D[n] * wk.q[n] : 0.0)
        wk.w[n] = y
        wk.done[n] = true
    end
    push!(wk.touched, Int32(n))
    return y
end

function _inb_rec_reset!(wk::_InbWork)
    @inbounds for n in wk.touched
        wk.w[n] = 0.0
        wk.done[n] = false
    end
    empty!(wk.touched)
end

# Backward pass: wk.q = L[s, :]; true if done entirely by the heap (the
# animals touched are then in wk.anc).
function _inb_bwd_adaptive!(wk::_InbWork, s, lo, sire, dam)
    q = wk.q
    # heap trace from s while it is cheaper than scanning the rest of lo:j;
    # at the switch every animal above the heap's top is done, so the scan
    # continues from there
    queued, heap, anc = wk.queued, wk.heap, wk.anc
    empty!(anc)
    @inbounds q[s] = 1.0
    _heap_push!(heap, Int32(s)); @inbounds queued[s] = true
    start = 0
    cost = 0.0
    @inbounds while !isempty(heap)
        j = Int(heap[1])
        cost += _INB_KAPPA * log2(length(heap) + 2)
        if cost > j - lo
            start = j
            break
        end
        _heap_pop!(heap)
        queued[j] = false
        push!(anc, Int32(j))
        r = q[j]
        for p in (sire[j], dam[j])
            p > 0 || continue
            q[p] += 0.5r
            queued[p] || (queued[p] = true; _heap_push!(heap, p))
        end
    end
    traced = start == 0
    if !traced
        @inbounds for p in heap
            queued[p] = false
        end
        empty!(heap)
        @inbounds for j = start:-1:lo
            qj = q[j]
            qj == 0.0 && continue
            p = sire[j]; p > 0 && (q[p] += 0.5qj)
            p = dam[j];  p > 0 && (q[p] += 0.5qj)
        end
    end
    return traced
end

# out[k] = A[s, mates[k]] (mates sorted and unique).
# Returns 0 (no budgeted try), 1 (a try that fitted) or 2 (a try that ran out).
function _inb_sire!(out, wk::_InbWork, s::Int, mates, sire, dam, D, lomin, na, try_rec::Bool)
    q, w = wk.q, wk.w
    lo = Int(lomin[s])
    traced = _inb_bwd_adaptive!(wk, s, lo, sire, dam)
    hi = Int(mates[end])
    budget = floor(Int, (hi - lo + 1) / _INB_KAPPA_REC)
    est = 0.0                         # upper bound on the animals visited
    @inbounds for d in mates
        est += na[d]
    end
    sure = est <= budget              # the recursion cannot run out
    ok = sure || (try_rec && length(mates) <= budget)
    status = ok && !sure ? 1 : 0
    if ok
        @inbounds for k in eachindex(mates)
            y = _inb_rec!(wk, Int(mates[k]), s, lo, sire, dam, D, lomin, budget)
            if isnan(y)
                ok = false
                status = 2
                break
            end
            out[k] = y
        end
        _inb_rec_reset!(wk)
    end
    if !ok
        @inbounds for k = lo:hi
            uk = k <= s ? D[k] * q[k] : 0.0
            ps, pd = sire[k], dam[k]
            w[k] = uk + 0.5 * ((ps >= lo ? w[ps] : 0.0) + (pd >= lo ? w[pd] : 0.0))
        end
        @inbounds for k in eachindex(mates)
            out[k] = w[mates[k]]
        end
        @inbounds fill!(view(w, lo:hi), 0.0)
    end
    if traced
        @inbounds for j in wk.anc
            q[j] = 0.0
        end
    else
        @inbounds fill!(view(q, lo:s), 0.0)
    end
    return status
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
    nt = clamp(fld(_INB_MAXWORK, 17 * N), 1, Threads.nthreads())
    works = Vector{_InbWork}(undef, nt)
    bufs = [Float64[] for _ = 1:nt]
    tries = zeros(Int, 2, nt)         # budgeted tries and failures per task
    try_rec = true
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
                st = _inb_sire!(buf, wk, s, mates, sire, dam, D, lomin, na,
                                try_rec || g % _INB_PROBE == 0)
                st > 0 && (tries[1, t] += 1)
                st == 2 && (tries[2, t] += 1)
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
        ntry, nfail = sum(view(tries, 1, :)), sum(view(tries, 2, :))
        ntry > 0 && (try_rec = nfail <= _INB_FAILMAX * ntry)
        fill!(tries, 0)
        for k = a:b                   # Mendelian sampling variances of this depth
            i = order[k]
            s, d = sire[i], dam[i]
            D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))
        end
        a = b + 1
    end
    return K
end
