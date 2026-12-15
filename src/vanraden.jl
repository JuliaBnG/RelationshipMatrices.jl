# Unknown parents with the mean inbreeding of the birth year (VanRaden 1992;
# Aguilar and Misztal 2008, J. Dairy Sci. 91:1669, as in inbupgf90 --yob):
# an unknown parent of an animal born in year y is a phantom related to every
# other animal by c_y = 2F̄_y, where F̄_y is the mean inbreeding of the animals
# born in y whose parents are both known (0 if there are none), at the fixed
# point. Animals with an unknown parent then have F = F̄ of their year.
#
# With L = I - P (P the parent matrix, ½ per known parent) and w_i half the
# number of unknown parents of i, L A L' = M with M_ij = w_i w_j c_max(y_i, y_j)
# off the diagonal, so A = T (Ď + W C W) T', T = L⁻¹, where Ď is the usual
# Mendelian sampling variance with an unknown parent entering as K = c_y (in
# place of 0): Ď_i = 1 - ¼K_s - ¼K_d. With the years sorted, C = c_K 11' -
# Σ_{k≥2} (c_k - c_{k-1}) b_k b_k' (b_k = 1[y < y_k]) has rank ≤ K (years), so
# A = T Ď T' + U S U' with U = T W [1 b_2 … b_K]. Everything is affine in c,
# so one pass gives F(c) as coefficients and the fixed point is a K × K solve.

function _vr_years(yob, N)
    length(yob) == N || throw(DimensionMismatch("yob needs one value per animal ($N)"))
    years = sort(unique(yob))
    yi = [searchsortedfirst(years, y) for y in yob]
    return years, yi
end

# U = T W B (N × K), one forward pass
function _vr_U(sire, dam, yi, K)
    N = length(sire)
    U = zeros(N, K)
    @inbounds for i = 1:N
        s, d = sire[i], dam[i]
        w = 0.5 * ((s == 0) + (d == 0))
        if w > 0
            U[i, 1] = w
            for k = 2:K
                yi[i] < k && (U[i, k] = w)
            end
        end
        if s > 0
            for k = 1:K
                U[i, k] += 0.5 * U[s, k]
            end
        end
        if d > 0
            for k = 1:K
                U[i, k] += 0.5 * U[d, k]
            end
        end
    end
    return U
end

# F of all animals as affine functions of c: column i of the (K+1) × N result
# holds [constant; coefficients of c_1..c_K]. Diagonal of T Ď T' by ancestor
# tracing (Meuwissen and Luo 1992), Ď carried as coefficients.
function _vr_Fcoef(sire, dam, yi, U)
    N, K = size(U)
    F = zeros(K + 1, N)
    Dc = zeros(K + 1, N)
    t = zeros(N)
    inheap = falses(N)
    heap = Int[]
    acc = zeros(K + 1)
    @inbounds for i = 1:N
        s, d = sire[i], dam[i]
        # Ď_i = 1 - ¼K_s - ¼K_d, K = 1 + F (known) or c_y (unknown)
        Dc[1, i] = 1.0
        for (p, q) in ((s, 1), (d, 2))
            if p > 0
                Dc[1, i] -= 0.25
                for r = 1:K+1
                    Dc[r, i] -= 0.25 * F[r, p]
                end
            else
                Dc[1+yi[i], i] -= 0.25
            end
        end
        if s == 0 || d == 0
            F[1+yi[i], i] = 0.5                       # F̄ of the year = c/2
            continue
        end
        # a_ii = Σ_j T_ij² Ď_j + Σ_r σ_r U_ir², σ = (c_K, -(c_k - c_{k-1}))
        fill!(acc, 0.0)
        t[i] = 1.0
        push!(heap, i)
        inheap[i] = true
        while !isempty(heap)
            j = _vr_popmax!(heap)
            inheap[j] = false
            tj = t[j]
            t[j] = 0.0
            tj2 = tj * tj
            for r = 1:K+1
                acc[r] += tj2 * Dc[r, j]
            end
            for p in (sire[j], dam[j])
                p > 0 || continue
                t[p] += 0.5 * tj
                inheap[p] || (_vr_push!(heap, p); inheap[p] = true)
            end
        end
        for m = 1:K
            v = (m == K ? U[i, 1]^2 : 0.0)
            m ≥ 2 && (v -= U[i, m]^2)
            m ≤ K - 1 && (v += U[i, m+1]^2)
            acc[1+m] += v
        end
        acc[1] -= 1.0
        F[:, i] .= acc
    end
    return F
end

# binary max-heap on Int
function _vr_push!(h, x)
    push!(h, x)
    i = length(h)
    @inbounds while i > 1
        p = i >> 1
        h[p] ≥ h[i] && break
        h[p], h[i] = h[i], h[p]
        i = p
    end
end
function _vr_popmax!(h)
    @inbounds top = h[1]
    x = pop!(h)
    n = length(h)
    n == 0 && return top
    @inbounds begin
        h[1] = x
        i = 1
        while true
            l = 2i
            l > n && break
            r = l + 1
            c = (r ≤ n && h[r] > h[l]) ? r : l
            h[i] ≥ h[c] && break
            h[i], h[c] = h[c], h[i]
            i = c
        end
    end
    return top
end

# the fixed point c = 2F̄(c), F̄_y the mean F of year y's animals with both
# parents known; returns c and the inbreeding of all animals
function _vr_solve(sire, dam, yi, K)
    U = _vr_U(sire, dam, yi, K)
    Fc = _vr_Fcoef(sire, dam, yi, U)
    N = length(sire)
    M = zeros(K, K + 1)
    nk = zeros(Int, K)
    for i = 1:N
        (sire[i] > 0 && dam[i] > 0) || continue
        nk[yi[i]] += 1
        M[yi[i], :] .+= Fc[:, i]
    end
    for k = 1:K
        nk[k] > 0 && (M[k, :] ./= nk[k])
    end
    # c = 2(M0 + M1 c)  ⇒  (I - 2M1) c = 2M0
    c = (I - 2M[:, 2:end]) \ (2M[:, 1])
    F = vec(Fc[1, :]' .+ c' * Fc[2:end, :])
    return c, F, U
end

function _vr_parts(ped, yob)
    validate_pedigree(ped)
    N = _nrows(ped)
    sire = _column(ped, :sire)
    dam = _column(ped, :dam)
    years, yi = _vr_years(yob, N)
    K = length(years)
    c, F, U = _vr_solve(sire, dam, yi, K)
    return (; sire, dam, years, yi, K, c, F, U)
end

"""
    vanraden_fbar(ped, yob) -> NamedTuple

The mean inbreeding of each birth year under VanRaden's (1992) assumption
for unknown parents, as in Aguilar and Misztal (2008) and `inbupgf90
--yob`: an unknown parent of an animal born in year ``y`` is related to
every other animal by ``2\\bar F_y``, where ``\\bar F_y`` is the mean
inbreeding of the animals born in ``y`` with both parents known (0 if there
are none). Animals with an unknown parent then have ``F = \\bar F_y``. The
means depend on the inbreeding they imply; the fixed point is computed
exactly (`inbupgf90` iterates `--niter` rounds, 1 by default).

`yob` is the birth year (any sortable value) of each animal of `ped`.

Returns `(year, Fbar, F)`: the sorted years, ``\\bar F`` of each, and the
inbreeding of every animal. See [`nrm`](@ref) and [`nrm_diag`](@ref) with
`yob`.
"""
function vanraden_fbar(ped, yob)
    p = _vr_parts(ped, yob)
    return (year = p.years, Fbar = p.c ./ 2, F = p.F)
end

# A[ids, ids] under VanRaden's assumption: T Ď T' by the Colleau engine with
# the modified Mendelian variances, plus U S U'
function _nrm_vanraden(ped, ids, yob, ::Type{T}) where {T}
    p = _vr_parts(ped, yob)
    N = length(p.sire)
    Dv = Vector{Float64}(undef, N)
    @inbounds for i = 1:N
        s, d = p.sire[i], p.dam[i]
        cu = p.c[p.yi[i]]
        Dv[i] = 1.0 - 0.25 * (s > 0 ? 1 + p.F[s] : cu) - 0.25 * (d > 0 ? 1 + p.F[d] : cu)
    end
    A22 = _nrm_subset(ped, ids, Float64; D = Dv)
    K = p.K
    σ = zeros(K)
    σ[1] = p.c[K]
    for k = 2:K
        σ[k] = -(p.c[k] - p.c[k-1])
    end
    Ui = p.U[ids, :]
    A22 .+= Ui * (σ .* Ui')
    n2 = length(ids)
    @inbounds for c = 1:n2, l = c+1:n2           # exact symmetry
        A22[c, l] = A22[l, c]
    end
    return T.(A22)
end

# dense A under VanRaden's assumption: the subset engine on all animals, so
# that both use c of the later birth year (the tabular recursion, with c of
# the later animal in pedigree order, gives the same on a pedigree sorted by
# birth year, as inbupgf90 sorts it)
_nrm_vanraden_dense(ped, yob, ::Type{T}) where {T} = _nrm_vanraden(ped, 1:_nrows(ped), yob, T)
