# The modified indirect method (MI) of Huang, Hirama, Baba, Kawakami, Yamazaki
# and Hagiya (2026, Genet Sel Evol 58, doi:10.1186/s12711-026-01035-y),
# written from the paper's equations (not their Fortran code), without
# metafounders (unknown parents unrelated and non-inbred):
#
#   - animals in blocks of equal longest ancestral path (LAP = depth);
#     within a block, sires in parallel;
#   - per sire s: the row L[s, :] over the ancestors of s (here by a heap
#     trace; the paper uses Sargolzaei & Iwaisaki's LAP-ordered list), and
#     init[m] = D[m] L[s, m] (their Eq. 2, replacing backward substitution);
#   - per mate d of s: y[d] = A[d, s] by the memoised recursion of their
#     Eq. 4, y[n] = (y[s_n] + y[d_n]) / 2 + init[n], computed only for d and
#     its ancestors and shared by all mates of s (flag vector);
#   - F of an offspring of s and d is y[d] / 2.
#
#   huang_mi(sire, dam) -> F
const RM = RelationshipMatrices

struct _MIWork
    v::Vector{Float64}      # L[s, :] on the ancestors of s
    init::Vector{Float64}   # D[m] L[s, m]
    y::Vector{Float64}      # memoised A[n, s]
    flag::BitVector
    queued::BitVector
    heap::Vector{Int32}
    anc::Vector{Int32}
    touched::Vector{Int32}
end
_MIWork(n) = _MIWork(zeros(n), zeros(n), zeros(n), falses(n), falses(n), Int32[], Int32[], Int32[])

function _mi_rowL!(w::_MIWork, s, sire, dam, D)
    v, queued, heap, anc = w.v, w.queued, w.heap, w.anc
    empty!(anc)
    @inbounds v[s] = 1.0
    RM._heap_push!(heap, Int32(s)); @inbounds queued[s] = true
    @inbounds while !isempty(heap)
        j = RM._heap_pop!(heap)
        queued[j] = false
        push!(anc, j)
        w.init[j] = D[j] * v[j]
        for p in (sire[j], dam[j])
            p > 0 || continue
            v[p] += 0.5 * v[j]
            queued[p] || (queued[p] = true; RM._heap_push!(heap, p))
        end
    end
end

function _mi_y!(w::_MIWork, n, sire, dam)
    n == 0 && return 0.0
    @inbounds w.flag[n] && return w.y[n]
    @inbounds val = 0.5 * (_mi_y!(w, sire[n], sire, dam) + _mi_y!(w, dam[n], sire, dam)) + w.init[n]
    @inbounds (w.y[n] = val; w.flag[n] = true)
    push!(w.touched, Int32(n))
    return val
end

function _mi_reset!(w::_MIWork)
    @inbounds for n in w.touched
        w.flag[n] = false; w.y[n] = 0.0
    end
    @inbounds for j in w.anc
        w.v[j] = 0.0; w.init[j] = 0.0
    end
    empty!(w.touched)
end

function huang_mi(sire0::AbstractVector{<:Integer}, dam0::AbstractVector{<:Integer})
    N = length(sire0)
    sire = Int32.(sire0); dam = Int32.(dam0)
    depth = zeros(Int32, N)
    @inbounds for i = 1:N
        s, d = sire[i], dam[i]
        depth[i] = max(s > 0 ? depth[s] + 1 : 0, d > 0 ? depth[d] + 1 : 0)
    end
    # sort by (depth, sire, dam); blocks of equal depth; groups of equal sire
    ord = sortperm(collect(zip(depth, sire, dam)))
    F = zeros(N); D = zeros(N)
    nt = Threads.nthreads()
    works = [_MIWork(N) for _ = 1:nt]
    i = 1
    while i <= N
        j = i
        while j < N && depth[ord[j+1]] == depth[ord[i]]; j += 1; end
        blk = @view ord[i:j]
        # sire groups within the block: start indices
        starts = [1]
        for k = 2:length(blk)
            sire[blk[k]] != sire[blk[k-1]] && push!(starts, k)
        end
        push!(starts, length(blk) + 1)
        ng = length(starts) - 1
        function dogroups(gs, w)
            for g in gs
                a, b = starts[g], starts[g+1] - 1
                s = Int(sire[blk[a]])
                if s == 0
                    for k = a:b; F[blk[k]] = 0.0; end
                    continue
                end
                _mi_rowL!(w, s, sire, dam, D)
                k = a
                while k <= b
                    d = Int(dam[blk[k]])
                    f = d == 0 ? 0.0 : 0.5 * _mi_y!(w, d, sire, dam)
                    while k <= b && dam[blk[k]] == d
                        F[blk[k]] = f; k += 1
                    end
                end
                _mi_reset!(w)
            end
        end
        if nt == 1 || ng < 2nt
            dogroups(1:ng, works[1])
        else
            @sync for t = 1:nt
                Threads.@spawn dogroups(t:nt:ng, works[t])
            end
        end
        @inbounds for k in blk
            s, d = sire[k], dam[k]
            D[k] = 1.0 - 0.25 * ((s > 0 ? 1.0 + F[s] : 0.0) + (d > 0 ? 1.0 + F[d] : 0.0))
        end
        i = j + 1
    end
    return F
end
