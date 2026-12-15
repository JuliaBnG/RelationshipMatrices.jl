# A22 = A[ids, ids] by Colleau's (2002) indirect method, A e_k = L D L' e_k,
# with:
#   - the pedigree pruned to the requested animals and their ancestors;
#   - columns in blocks of B, which share one backward and one forward pass;
#     the work array holds the block's values of one animal next to each other
#     (B × animals), so each pedigree row is read once per block and the inner
#     loop runs over the block. The passes are bound by memory traffic, so B
#     is chosen to keep a task's work array within `_A22_CACHE` bytes
#     (between 1 and 16): on a 237,154-animal pedigree, B = 4 was fastest
#     (8 threads, Ryzen 9 3900X), and larger blocks were slower;
#   - the backward pass limited to the block's targets and their ancestors'
#     index range, the forward pass to that range up to the last requested
#     animal;
#   - one work array per task, no allocation inside the passes;
#   - the lower triangle copied onto the upper, so the result is exactly
#     symmetric.

const _A22_CACHE = 6 * 2^20
# Work arrays take 8B bytes per animal per task; their total is capped at this
# many bytes by using fewer tasks on very large pedigrees.
const _A22_MAXWORK = 2^31

# `D`: Mendelian sampling variances of all N animals to use in place of the
# usual ones (VanRaden's unknown parents, `_nrm_vanraden`)
function _nrm_subset(ped, ids::AbstractVector{<:Integer}, ::Type{T}; D::Union{Nothing,Vector{Float64}} = nothing) where {T<:AbstractFloat}
    N = _nrows(ped)
    n2 = length(ids)
    for id in ids
        (1 <= id <= N) || throw(BoundsError("ID $id out of bounds for pedigree with $N individuals"))
    end
    n2 == 0 && return zeros(T, 0, 0)
    sire0 = _column(ped, :sire)
    dam0 = _column(ped, :dam)

    # prune to the targets and their ancestors (order kept: parents first)
    keep = falses(N)
    @inbounds for id in ids
        keep[id] = true
    end
    @inbounds for i = N:-1:1
        keep[i] || continue
        s, d = sire0[i], dam0[i]
        s > 0 && (keep[s] = true)
        d > 0 && (keep[d] = true)
    end
    newid = zeros(Int32, N)
    n = 0
    @inbounds for i = 1:N
        keep[i] && (n += 1; newid[i] = n)
    end
    sire = Vector{Int32}(undef, n)
    dam = Vector{Int32}(undef, n)
    old = Vector{Int}(undef, n)
    @inbounds for i = 1:N
        keep[i] || continue
        k = newid[i]
        s, d = sire0[i], dam0[i]
        sire[k] = s > 0 ? newid[s] : 0
        dam[k] = d > 0 ? newid[d] : 0
        old[k] = i
    end
    tgt = [Int(newid[id]) for id in ids]
    np = n                            # not reassigned below (closure capture)

    # Mendelian sampling variances, and the oldest ancestor of each animal
    Dg = D
    K = Dg === nothing ? _nrm_diag((sire = sire, dam = dam), n) : Float64[]
    D = Vector{Float64}(undef, n)
    lomin = Vector{Int32}(undef, n)
    @inbounds for i = 1:n
        s, d = sire[i], dam[i]
        D[i] = Dg === nothing ? 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0)) : Dg[old[i]]
        l = Int32(i)
        s > 0 && (l = min(l, lomin[s]))
        d > 0 && (l = min(l, lomin[d]))
        lomin[i] = l
    end
    hi = maximum(tgt)

    # columns in order of target, in blocks
    B = clamp(prevpow(2, max(1, fld(_A22_CACHE, 8np))), 1, 16)
    cols = sortperm(tgt)
    nb = cld(n2, B)
    nt = clamp(fld(_A22_MAXWORK, 8 * B * np), 1, min(Threads.nthreads(), nb))
    A22 = Matrix{T}(undef, n2, n2)

    function run_blocks(bs)
        W = zeros(Float64, B, np)
        for b in bs
            cb = cols[(b-1)*B+1:min(b * B, n2)]
            m = length(cb)
            top = 0
            lo = np
            @inbounds for j = 1:m
                t = tgt[cb[j]]
                W[j, t] += 1.0
                top = max(top, t)
                lo = min(lo, Int(lomin[t]))
            end
            # backward: W = L' E over lo:top
            @inbounds for i = top:-1:lo
                s, d = sire[i], dam[i]
                nz = false
                for j = 1:B
                    nz |= W[j, i] != 0.0
                end
                nz || continue
                if s > 0
                    @simd for j = 1:B
                        W[j, s] += 0.5 * W[j, i]
                    end
                end
                if d > 0
                    @simd for j = 1:B
                        W[j, d] += 0.5 * W[j, i]
                    end
                end
            end
            # forward: W = L (D W) over lo:hi (D W is zero above top)
            @inbounds for i = lo:hi
                s, d = sire[i], dam[i]
                Di = i <= top ? D[i] : 0.0
                if s >= lo && d >= lo
                    @simd for j = 1:B
                        W[j, i] = Di * W[j, i] + 0.5 * (W[j, s] + W[j, d])
                    end
                elseif s >= lo
                    @simd for j = 1:B
                        W[j, i] = Di * W[j, i] + 0.5 * W[j, s]
                    end
                elseif d >= lo
                    @simd for j = 1:B
                        W[j, i] = Di * W[j, i] + 0.5 * W[j, d]
                    end
                else
                    @simd for j = 1:B
                        W[j, i] = Di * W[j, i]
                    end
                end
            end
            # rows of the block's columns: one contiguous read of W per animal
            @inbounds for l = 1:n2
                r = tgt[l]
                for j = 1:m
                    A22[l, cb[j]] = T(W[j, r])
                end
            end
            @inbounds fill!(view(W, :, lo:hi), 0.0)
        end
        return nothing
    end

    if nt == 1
        run_blocks(1:nb)
    else
        @sync for t = 1:nt
            Threads.@spawn run_blocks(t:nt:nb)
        end
    end

    # exact symmetry: the lower triangle onto the upper
    tb = 64                                  # blocked transpose
    @inbounds for cb0 = 1:tb:n2, lb0 = cb0:tb:n2
        for c = cb0:min(cb0 + tb - 1, n2), l = max(lb0, c + 1):min(lb0 + tb - 1, n2)
            A22[c, l] = A22[l, c]
        end
    end
    return A22
end
