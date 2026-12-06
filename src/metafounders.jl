# Metafounders (Legarra et al., 2015): pseudo-individuals for the base
# populations, related by a given matrix Γ. Pedigree coding as for unknown
# parent groups: an unknown parent from metafounder g is coded -g; animals
# occupy rows 1:N and metafounder g row N + g.

function _check_gamma(Γ::AbstractMatrix{<:Real}, ng::Integer)
    size(Γ) == (ng, ng) || throw(DimensionMismatch(
        "Γ must be $ng × $ng, one row per metafounder coded in the pedigree (−1 … −$ng)"))
    issymmetric(Γ) || throw(ArgumentError("Γ must be symmetric"))
    F = cholesky(Symmetric(Matrix{Float64}(Γ)); check = false)
    issuccess(F) || throw(ArgumentError("Γ must be positive definite"))
    return F
end

# Diagonal of A^Γ for the animals, a_ii = 1 + ½ a_sd, by the algorithm of
# Meuwissen and Luo (1992) extended to metafounders: the path coefficients
# that reach metafounders are collected in w, and a_ii = Σⱼ Lᵢⱼ² Dⱼ + w'Γw.
# Also returns the Mendelian sampling variances D (in units of σ²).
function _mf_diag(s::Vector{Int}, d::Vector{Int}, Γ::AbstractMatrix{Float64})
    N, ng = length(s), size(Γ, 1)
    K = Vector{Float64}(undef, N)
    D = Vector{Float64}(undef, N)
    L = zeros(N)
    w = zeros(ng)
    queued = falses(N)
    heap = Int32[]
    family = Dict{Tuple{Int,Int},Float64}()
    selfrel(p) = p > 0 ? K[p] : (p < 0 ? Γ[-p, -p] : 0.0)
    @inbounds for i in 1:N
        si, di = s[i], d[i]
        D[i] = 1.0 - 0.25 * (selfrel(si) + selfrel(di))
        D[i] > 0 || throw(ArgumentError(
            "row $i: Mendelian sampling variance $(D[i]) ≤ 0; check Γ (self-relationships ≥ 2?)"))
        if si == 0 || di == 0
            K[i] = 1.0
            continue
        end
        key = (si, di)
        k = get(family, key, -1.0)
        if k >= 0
            K[i] = k
            continue
        end
        acc = 0.0
        L[i] = 1.0
        _heap_push!(heap, Int32(i))
        while !isempty(heap)
            j = _heap_pop!(heap)
            r = L[j]
            L[j] = 0.0
            queued[j] = false
            acc += r * r * D[j]
            for p in (s[j], d[j])
                if p > 0
                    L[p] += 0.5 * r
                    if !queued[p]
                        queued[p] = true
                        _heap_push!(heap, Int32(p))
                    end
                elseif p < 0
                    w[-p] += 0.5 * r
                end
            end
        end
        acc += dot(w, Γ * w)
        fill!(w, 0.0)
        K[i] = acc
        family[key] = acc
    end
    return K, D
end

"""
    ainv_mf(ped, Γ::AbstractMatrix{<:Real}) -> SparseMatrixCSC{Float64, Int32}

Sparse inverse of the relationship matrix with metafounders,
``(\\mathbf{A}^{\\Gamma})^{-1}`` (Legarra et al., 2015), for a given
metafounder relationship matrix ``\\boldsymbol{\\Gamma}``.

# Background
Metafounders are pseudo-individuals standing for the base populations.
Their breeding values have covariance ``\\boldsymbol{\\Gamma}\\sigma^2``, so
founders from the same base are related (``\\gamma_{gg}``, the
self-relationship of metafounder ``g``) and bases are related to each
other (``\\gamma_{gh}``). Every animal is then ``u_i = \\tfrac12 u_s +
\\tfrac12 u_d + m_i`` with both parents known (an animal or a
metafounder), and

```math
(\\mathbf{A}^{\\Gamma})^{-1} = \\sum_i b_i\\, \\mathbf{t}_i \\mathbf{t}_i' +
\\begin{bmatrix} \\mathbf{0} & \\mathbf{0} \\\\ \\mathbf{0} & \\boldsymbol{\\Gamma}^{-1} \\end{bmatrix},
\\qquad b_i = \\frac{1}{1 - \\tfrac14 a_{ss} - \\tfrac14 a_{dd}},
```

with ``\\mathbf{t}_i`` holding ``1`` at ``i`` and ``-\\tfrac12`` at its
parents, and ``a_{pp}`` the self-relationship of parent ``p``: ``1 + F_p``
for an animal, ``\\gamma_{gg}`` for metafounder ``g``. The inbreeding
coefficients ``F`` include the relationships through ``\\boldsymbol{\\Gamma}``
(``a_{ii} = 1 + \\tfrac12 a_{sd}``); they are computed by the algorithm of
Meuwissen and Luo (1992) extended to metafounders. With
``\\boldsymbol{\\Gamma}`` estimated on the scale of allele frequencies 0.5,
``\\mathbf{A}^{\\Gamma}`` is compatible with a genomic relationship matrix
computed with ``p = 0.5`` (``G_{05}``), as in [`hinv`](@ref) with
`metafounders`.

# Pedigree coding
As for [`ainv_upg`](@ref): columns `:sire` and `:dam`; animals `1:N` in
rows `1:N`, parents before offspring; an unknown parent from metafounder `g`
is coded `-g` (`g ∈ 1:n_g`); `0` is an unknown parent outside any
metafounder (a base animal unrelated to everything, as in [`ainv`](@ref)).
Metafounder `g` is row and column `N + g` of the result.

# Arguments
- `ped`: pedigree table as above.
- `Γ`: symmetric positive definite ``n_g \\times n_g`` metafounder
  relationship matrix, ``n_g`` the number of metafounders coded in `ped`.

# Returns
- `SparseMatrixCSC{Float64, Int32}` of size ``(N + n_g) \\times (N + n_g)``.

See [`nrm_mf`](@ref) for the dense ``\\mathbf{A}^{\\Gamma}``.

# Examples
```jldoctest
using DataFrames, LinearAlgebra, RelationshipMatrices

# two metafounders; animals 1–2 from base 1, animal 3 from base 2
ped = DataFrame(sire = [-1, -1, 1, 3], dam = [-1, -1, -2, 2])
Γ = [0.6 0.2; 0.2 0.4]
Ai = ainv_mf(ped, Γ)
size(Ai), Matrix(Ai) * nrm_mf(ped, Γ) ≈ I
# output
((6, 6), true)
```
"""
function ainv_mf(ped, Γ::AbstractMatrix{<:Real})
    s, d, ng = _split_groups(ped)
    N = length(s)
    Γf = Matrix{Float64}(Γ)
    FΓ = _check_gamma(Γf, ng)
    _, D = _mf_diag(s, d, Γf)
    col(p) = p > 0 ? p : (p < 0 ? N - p : 0)
    I, J, V = Int32[], Int32[], Float64[]
    sizehint!(I, 9N + ng^2)
    sizehint!(J, 9N + ng^2)
    sizehint!(V, 9N + ng^2)
    for i in 1:N
        b = 1 / D[i]
        ps = (col(s[i]), col(d[i]))
        push!(I, i); push!(J, i); push!(V, b)
        for p in ps
            p == 0 && continue
            push!(I, i, p); push!(J, p, i); push!(V, -b / 2, -b / 2)
            for q in ps
                q == 0 && continue
                push!(I, p); push!(J, q); push!(V, b / 4)
            end
        end
    end
    Γi = inv(FΓ)
    for h in 1:ng, g in 1:ng
        push!(I, N + g); push!(J, N + h); push!(V, (Γi[g, h] + Γi[h, g]) / 2)
    end
    return sparse(I, J, V, N + ng, N + ng)
end

"""
    nrm_mf(ped, Γ::AbstractMatrix{<:Real}) -> Matrix{Float64}

Dense relationship matrix with metafounders, ``\\mathbf{A}^{\\Gamma}``
(Legarra et al., 2015), by the tabular method: metafounder `g` (row and
column `N + g`) has relationships ``\\boldsymbol{\\Gamma}``; for animal `i`
with parents `s` and `d` (animals, metafounders `-g`, or `0`),
``a_{ij} = \\tfrac12(a_{sj} + a_{dj})`` for earlier `j` and
``a_{ii} = 1 + \\tfrac12 a_{sd}``. Pedigree coding and layout as in
[`ainv_mf`](@ref), whose result is the inverse of this matrix.
``O((N + n_g)^2)`` memory: for small pedigrees and checks.
"""
function nrm_mf(ped, Γ::AbstractMatrix{<:Real})
    s, d, ng = _split_groups(ped)
    N = length(s)
    _check_gamma(Γ, ng)
    M = N + ng
    A = zeros(M, M)
    A[N+1:M, N+1:M] .= Γ
    col(p) = p > 0 ? p : (p < 0 ? N - p : 0)
    rel(x, j) = x == 0 ? 0.0 : A[x, j]
    order = [N+1:M; 1:N]                     # metafounders first, then animals
    for (k, i) in enumerate(order)
        i > N && continue
        ps, pd = col(s[i]), col(d[i])
        for j in order[1:k-1]
            v = 0.5 * (rel(ps, j) + rel(pd, j))
            A[i, j] = v
            A[j, i] = v
        end
        A[i, i] = 1 + 0.5 * (ps == 0 || pd == 0 ? 0.0 : A[ps, pd])
    end
    return A
end

# Columns `ids` of A^Γ restricted to rows `ids` (A₂₂(Γ)), from the sparse
# Cholesky factor of (A^Γ)⁻¹, without forming A^Γ.
function _nrm_mf_subset(Ai::SparseMatrixCSC, ids::AbstractVector{<:Integer}, ::Type{T}) where {T}
    F = cholesky(Symmetric(SparseMatrixCSC{Float64,Int}(Ai)))
    n, n2 = size(Ai, 1), length(ids)
    E = zeros(n, n2)
    for (c, i) in enumerate(ids)
        E[i, c] = 1.0
    end
    X = F \ E
    A22 = Matrix{T}(X[ids, :])
    return (A22 .+ A22') ./ 2
end
