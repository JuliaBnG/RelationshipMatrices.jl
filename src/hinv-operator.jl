"""
    HinvAPYOperator

``H^{-1}`` of single-step GBLUP with the APY inverse of ``G`` as a linear
operator, built by [`hinv_apy_operator`](@ref): it holds the factors of
``H^{-1}``, not the matrix, and supports `mul!(y, H, x)`, `H * x`,
`diag(H)`, `size(H)` and `eltype(H)`, for iterative solvers.

Stored:

- ``A^{-1}`` (sparse; ``(A^\\Gamma)^{-1}`` with metafounders);
- ``G^{*-1}_{cc}`` (dense, ``n_c \\times n_c``; the explicit inverse,
  which the diagonal needs anyway);
- ``P = G^{*-1}_{cc} G^*_{cn}`` (``n_c \\times n_n``) and ``M^{-1}``, the
  inverse APY conditional variances;
- the blocks of ``A^{-1}`` for ``A_{22}^{-1} = A^{22} - A^{21}(A^{11})^{-1}A^{12}``,
  with a sparse Cholesky factor of ``A^{11}``.

Memory ``O(n_c n_n + \\text{nnz}(A^{-1}) + \\text{nnz}(L_{11}))``, against
``n_c^2 + 2n_cn_n`` nonzeros (and their copies) for the explicit matrix.
``G^{*-1}_{cc}`` and ``P`` are stored in Float64, or in Float32 with
`dense_eltype = Float32`.
"""
struct HinvAPYOperator{TF,TD<:Union{Float32,Float64}}
    Ainv::SparseMatrixCSC{Float64,Int}        # symmetric, Nt × Nt
    gen::Vector{Int}                          # rows of the genotyped animals
    core::Vector{Int}                         # positions in gen
    noncore::Vector{Int}
    Gcci::Matrix{TD}                          # G*_cc⁻¹, symmetric, n_c × n_c
    P::Matrix{TD}                             # n_c × n_n
    minv::Vector{Float64}                     # 1 ./ m
    A22::SparseMatrixCSC{Float64,Int}         # A²² block of A⁻¹ (n₂ × n₂)
    A12::SparseMatrixCSC{Float64,Int}         # A¹² (n₁ × n₂)
    A21::SparseMatrixCSC{Float64,Int}         # A²¹ = A¹²' stored, for threaded products
    F11::TF                                   # sparse Cholesky of A¹¹, or nothing
    dg::Vector{Float64}                       # diag(H⁻¹)
    tau::Float64
    omega::Float64
end

"""
    hinv_apy_operator(ped, gt::AbstractMatrix{Int8}, p, genotyped_ids, core;
                      method = :vanraden1, maf = 0.0, loci = nothing, delta = 0.0,
                      tau = 1.0, omega = 1.0, tune = false, metafounders = nothing,
                      diag = :approx, dense_eltype = Float64)
        -> HinvAPYOperator

The ``H^{-1}`` of [`hinv_apy`](@ref), with the same arguments and the
same numbers, as an operator ([`HinvAPYOperator`](@ref)) instead of a
sparse matrix: `H * x == hinv_apy(…) * x` to rounding, without the
``n_c^2 + 2n_cn_n`` nonzeros of the APY block.

One product ``y = H^{-1}x`` costs a sparse product with ``A^{-1}``, two
dense products with ``P`` (``2n_cn_n`` flops each), one with
``G^{*-1}_{cc}`` (``2n_c^2``), and a sparse triangular pair with the
factor of ``A^{11}``. All but the triangular pair are threaded (Julia
threads). The dense products are bound by memory bandwidth: their kernels
stream each matrix once per product, whatever the number of right-hand
sides, at close to the bandwidth of the machine (about twice as fast as
BLAS `gemv` and `potrs` on a 16-core Ryzen 9 5950X). `x` may be a vector
or a matrix (one column per right-hand side).

`diag`: the diagonal of ``H^{-1}``, which iterative solvers use for the
preconditioner. On the genotyped rows it needs ``\\operatorname{diag}(A_{22}^{-1})``:

- `:approx` (default) takes ``\\operatorname{diag}(A^{22})``, the block of
  ``A^{-1}``, in its place. This costs nothing, and it affects only the
  preconditioner, not the solution.
- `:exact` computes ``\\operatorname{diag}(A_{22}^{-1})`` from the column
  norms of ``L_{11}^{-1}A^{12}``, built once in sparse form. Its cost
  depends on the fill of the factor of ``A^{11}``: negligible on a
  livestock pedigree (0.5 M nonzeros at N = 143k), but 571 s against
  42 s for `:approx` on a synthetic random-mating pedigree whose factor
  has 90 M nonzeros.

`diag(H)` returns the stored diagonal, which equals
`diag(hinv_apy(…))` only with `:exact`.

`dense_eltype = Float32` stores ``G^{*-1}_{cc}`` and ``P`` in single
precision, which halves their memory and the bytes the dense products
read. They are computed in Float64 and rounded once; the products still
accumulate in Float64, and both uses of ``P`` see the same rounded
matrix, so the operator stays linear and symmetric. It is the ``H^{-1}``
of a slightly perturbed ``G^{*-1}_{\text{APY}}`` (relative rounding of
about ``6 \times 10^{-8}`` in each element), so the solutions of a
system differ from those with Float64 by much less than any statistical
error, but more than the rounding of Float64. The diagonal is computed
from the Float64 matrices.
"""
function hinv_apy_operator(
    ped,
    gt::AbstractMatrix{Int8},
    p::AbstractVector{<:Real},
    genotyped_ids::AbstractVector{<:Integer},
    core::AbstractVector{<:Integer};
    method::Symbol = :vanraden1,
    maf::Real = 0.0,
    loci = nothing,
    delta::Real = 0.0,
    tau::Real = 1.0,
    omega::Real = 1.0,
    tune::Bool = false,
    metafounders::Union{Nothing,AbstractMatrix{<:Real}} = nothing,
    diag::Symbol = :approx,
    dense_eltype::Type = Float64,
)
    diag in (:exact, :approx) || throw(ArgumentError("diag must be :exact or :approx"))
    dense_eltype in (Float64, Float32) || throw(ArgumentError("dense_eltype must be Float64 or Float32"))
    S = _hinv_apy_setup(ped, gt, p, genotyped_ids, core; method, maf, loci, delta, tau,
                        omega, tune, metafounders)
    (; Gc, gd, nc, gen, Ainv, Nt) = S
    cr = S.core
    Fcc = cholesky(Symmetric(Gc[:, cr]); check = false)
    issuccess(Fcc) || throw(ArgumentError("G* of the core animals is not positive definite. Blend with A22 " *
                                          "(delta > 0, typically 0.05), or choose a core without duplicated genotypes."))
    P = Fcc \ Gc[:, nc]
    Gcci = inv(Fcc)
    Fcc = nothing
    m = [gd[j] - dot(view(Gc, :, j), view(P, :, k)) for (k, j) in enumerate(nc)]
    any(≤(0), m) && throw(ArgumentError("non-positive Mₙₙ: core set too small or G singular"))
    minv = 1 ./ m

    isgen = falses(Nt)
    isgen[gen] .= true
    un = findall(!, isgen)
    A22 = Ainv[gen, gen]
    A12 = Ainv[un, gen]
    F11 = if isempty(un)
        nothing
    else
        F = cholesky(Symmetric(Ainv[un, un]); check = false)
        issuccess(F) || throw(ArgumentError("the block of A⁻¹ of the animals without genotype is not positive definite"))
        F
    end

    # diagonal: A⁻¹ + τ diag(G*⁻¹_APY) − ω diag(A₂₂⁻¹), on the genotyped rows
    dapy = zeros(length(gen))
    dapy[cr] .= LinearAlgebra.diag(Gcci) .+ vec(sum(abs2.(P) .* minv'; dims = 2))
    dapy[nc] .= minv
    da22 = Vector(LinearAlgebra.diag(A22))
    if diag == :exact && F11 !== nothing
        W = sparse(F11.PtL \ A12)
        da22 .-= vec(sum(abs2, W; dims = 1))
    end
    dg = Vector(LinearAlgebra.diag(Ainv))
    dg[gen] .+= S.tau .* dapy .- S.omega .* da22
    return HinvAPYOperator(Ainv, gen, cr, nc, convert(Matrix{dense_eltype}, Gcci),
                           convert(Matrix{dense_eltype}, P), minv, A22, A12, sparse(A12'), F11, dg,
                           S.tau, S.omega)
end

Base.size(H::HinvAPYOperator) = (n = size(H.Ainv, 1); (n, n))
Base.size(H::HinvAPYOperator, d::Integer) = d <= 2 ? size(H.Ainv, 1) : 1
Base.eltype(::HinvAPYOperator) = Float64
LinearAlgebra.diag(H::HinvAPYOperator) = copy(H.dg)
LinearAlgebra.issymmetric(::HinvAPYOperator) = true

# y = S'x for CSC S, threaded over the columns of S (no write conflicts);
# for symmetric S this is Sx.
function _tmul!(y::AbstractVecOrMat, S::SparseMatrixCSC, x::AbstractVecOrMat)
    rv, nz = rowvals(S), nonzeros(S)
    size(x, 1) == size(S, 1) && size(y, 1) == size(S, 2) || throw(DimensionMismatch())
    Threads.@threads for j in 1:size(S, 2)
        r = nzrange(S, j)
        @inbounds for c in axes(x, 2)
            acc = 0.0
            for k in r
                acc += nz[k] * x[rv[k], c]
            end
            y[j, c] = acc
        end
    end
    return y
end

# y = A'x for dense column-major A, threaded over the columns of A: each
# column is read once, contiguously, for all columns of x. A may be Float32;
# the sums are in Float64.
function _dtmul!(y::AbstractMatrix{Float64}, A::Matrix{<:Union{Float32,Float64}}, x::AbstractMatrix{Float64})
    size(x, 1) == size(A, 1) && size(y, 1) == size(A, 2) && size(x, 2) == size(y, 2) ||
        throw(DimensionMismatch())
    Threads.@threads for j in axes(A, 2)
        @inbounds for c in axes(x, 2)
            s = 0.0
            @simd for i in axes(A, 1)
                s = muladd(Float64(A[i, j]), x[i, c], s)
            end
            y[j, c] = s
        end
    end
    return y
end

# y = Ax for dense column-major A: each task streams a range of columns of A
# into its own accumulator, which are then summed. A may be Float32; the sums
# are in Float64.
function _dmul!(y::AbstractMatrix{Float64}, A::Matrix{<:Union{Float32,Float64}}, x::AbstractMatrix{Float64})
    size(x, 1) == size(A, 2) && size(y, 1) == size(A, 1) && size(x, 2) == size(y, 2) ||
        throw(DimensionMismatch())
    n = size(A, 2)
    nt = max(1, min(Threads.nthreads(), n))
    acc = [zeros(size(y)) for _ in 1:nt]
    Threads.@threads for k in 1:nt
        w = acc[k]
        @inbounds for j in (div((k - 1) * n, nt) + 1):div(k * n, nt)
            for c in axes(x, 2)          # column j of A stays in cache across c
                xj = x[j, c]
                @simd for i in axes(A, 1)
                    w[i, c] = muladd(Float64(A[i, j]), xj, w[i, c])
                end
            end
        end
    end
    copyto!(y, acc[1])
    for k in 2:nt
        y .+= acc[k]
    end
    return y
end

function LinearAlgebra.mul!(y::AbstractVecOrMat, H::HinvAPYOperator, x::AbstractVecOrMat)
    size(x, 1) == size(H, 2) && size(y, 1) == size(H, 1) && size(x, 2) == size(y, 2) ||
        throw(DimensionMismatch("H is $(size(H)), x $(size(x)), y $(size(y))"))
    _tmul!(y, H.Ainv, x)
    x2 = convert(Matrix{Float64}, x[H.gen, :])
    xc = x2[H.core, :]
    # APY: u = M⁻¹(x_n − P'x_c); v_c = G*_cc⁻¹x_c − Pu; v_n = u
    k = size(x2, 2)
    u = H.minv .* (x2[H.noncore, :] .- _dtmul!(Matrix{Float64}(undef, length(H.noncore), k), H.P, xc))
    vc = _dtmul!(similar(xc), H.Gcci, xc)            # G*_cc⁻¹ is symmetric
    vc .-= _dmul!(similar(xc), H.P, u)
    # A₂₂⁻¹x₂ = A²²x₂ − A²¹(A¹¹)⁻¹A¹²x₂
    w = _tmul!(similar(x2), H.A22, x2)
    if H.F11 !== nothing
        z = H.F11 \ _tmul!(zeros(size(H.A12, 1), size(x2, 2)), H.A21, x2)
        w .-= _tmul!(similar(x2), H.A12, z)
    end
    w .*= -H.omega
    @views w[H.core, :] .+= H.tau .* vc
    @views w[H.noncore, :] .+= H.tau .* u
    @views y[H.gen, :] .+= w
    return y
end

Base.:*(H::HinvAPYOperator, x::AbstractVector) = mul!(zeros(size(H, 1)), H, x)
Base.:*(H::HinvAPYOperator, X::AbstractMatrix) = mul!(zeros(size(H, 1), size(X, 2)), H, X)
