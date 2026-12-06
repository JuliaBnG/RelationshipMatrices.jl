"""
    gamma_hat(ped, gt, genotyped_ids; method = :ml, correct = true,
              tol = 1e-8, maxiter = 1000)
        -> (Γ, p, Q, iterations, converged)

Estimate the relationships ``\\Gamma`` among metafounders from marker
genotypes and the pedigree (Garcia-Baccino et al., 2017), on the scale
of ``G_{05}`` (the genomic relationship matrix with all allele
frequencies 0.5, `grm(gt, fill(0.5, nloci))`), for use in
[`ainv_mf`](@ref) and [`hinv`](@ref)`(…; metafounders = Γ)`.

`ped` codes the unknown parents of each base population as `-g` for
metafounder `g`, as in [`ainv_mf`](@ref); a pedigree with unknown parents
`0` only is taken as one metafounder. `gt` holds the gene contents
`0, 1, 2`, loci × animals as in [`grm`](@ref), of the animals
`genotyped_ids` (columns in that order); impute missing genotypes first.

With ``\\tilde\\mu_i = 2p_i - 1`` the base gene contents of locus ``i``
(one per metafounder) on the scale centred at ``p = 0.5``, the gene
contents of the genotyped animals follow the genetic-group model
``\\mathbf m_i - \\mathbf 1 = Q\\tilde\\mu_i + W\\mathbf u_i``,
``\\mathbf u_i \\sim N(0, A\\,2p_iq_i)``, with ``Q`` the fractions of
ancestry from each metafounder ([`group_contributions`](@ref)), and ``A`` the
ordinary pedigree relationships. Then ``\\Gamma = 2\\Sigma_0``, with
``\\Sigma_0`` the second moments of ``\\tilde\\mu_i`` across loci, so that
``\\gamma = 8E[(p - 0.5)^2]``: this is what ``G_{05}`` measures between
base animals, whatever the coding of the reference alleles.

- `method = :ml` (default): ``\\tilde\\mu_i \\sim N(0, \\Sigma_0)`` and
  ``\\Sigma_0`` by maximum likelihood (the EM algorithm of Garcia-Baccino
  et al.) with one variance of gene content for all loci,
  ``\\sigma^2_m = \\overline{2\\hat p_i\\hat q_i}`` from the GLS estimates.
- `method = :ml_locus`: the EM as published, with ``\\sigma^2_{m_i} =
  2\\hat p_i\\hat q_i`` per locus, updated at each round. Because
  ``2p_iq_i`` is a function of ``\\tilde\\mu_i``, the likelihood weights
  give loci with extreme frequencies (large ``\\tilde\\mu_i^2``, small
  ``2p_iq_i``) the most weight, and ``\\hat\\Gamma`` is biased upwards: by
  about 0.012 (2–3 % of ``\\gamma``) in simulation, also with the true
  ``2p_iq_i`` and with symmetric base frequencies.
- `method = :gls`: ``\\hat{\\tilde\\mu}_i = (Q'A_{22}^{-1}Q)^{-1}Q'A_{22}^{-1}
  (\\mathbf m_i - \\mathbf 1)`` and ``\\hat\\Gamma = 2\\overline{\\hat{\\tilde\\mu}
  \\hat{\\tilde\\mu}'}``; with `correct = true` the mean sampling variance
  ``\\overline{2\\hat p_i\\hat q_i}\\,(Q'A_{22}^{-1}Q)^{-1}`` is subtracted
  first.
- `method = :naive`: the pedigree is ignored (least squares on ``Q``);
  biased upwards, for comparison only.

For a locus, ``\\hat p_i`` is the mean over the genotyped animals of the
fitted gene content ``Q\\hat\\mu_i``, over 2 (for one metafounder, the
base frequency itself). ``A_{22}^{-1}Q`` comes from the blocks of the
sparse ``A^{-1}``, without an ``n_2 \\times n_2`` matrix.

Returns `Γ` (``n_g \\times n_g``), the estimated base allele frequencies
`p` (``n_g \\times`` loci), `Q` of the genotyped animals, and, for
`:ml` and `:ml_locus`, the number of EM rounds and whether they converged (relative
change of ``\\Sigma_0`` below `tol`).
"""
function gamma_hat(
    ped,
    gt::AbstractMatrix{<:Integer},
    genotyped_ids::AbstractVector{<:Integer};
    method::Symbol = :ml,
    correct::Bool = true,
    tol::Real = 1e-8,
    maxiter::Integer = 1000,
)
    method in (:ml, :ml_locus, :gls, :naive) ||
        throw(ArgumentError("method must be :ml, :ml_locus, :gls or :naive"))
    s, d, ng = _split_groups(ped)
    N = length(s)
    if ng == 0
        s = [x == 0 ? -1 : x for x in s]
        d = [x == 0 ? -1 : x for x in d]
        ng = 1
    elseif any(==(0), s) || any(==(0), d)
        throw(ArgumentError("with metafounders, every unknown parent must be coded -g"))
    end
    gen = Vector{Int}(genotyped_ids)
    nl, n2 = size(gt)
    n2 == length(gen) || throw(DimensionMismatch("gt has $n2 columns (animals) for $(length(gen)) genotyped animals"))
    allunique(gen) && all(i -> 1 <= i <= N, gen) ||
        throw(ArgumentError("genotyped_ids must be distinct animals in 1:$N"))
    isempty(gt) || all(x -> 0 <= x <= 2, gt) || throw(ArgumentError("gt must hold gene contents 0, 1, 2"))
    Q = group_contributions((sire = s, dam = d))
    Q2 = Q[gen, :]
    any(c -> sum(c) == 0, eachcol(Q2)) &&
        throw(ArgumentError("some metafounder has no descendant among the genotyped animals"))
    AQ = method == :naive ? Q2 : _a22inv_times(s, d, gen, Q2)
    K = Symmetric(Q2' * AQ)
    isposdef(K) || throw(ArgumentError("Q'A₂₂⁻¹Q is singular: the metafounders cannot be separated"))
    B = _gt_cross(AQ, gt)                                # AQ'(M − 1), ng × nl
    w = vec(mean(Q2; dims = 1))                          # p̂ = (w'μ̃ + 1)/2
    pq(μ) = (p = clamp((dot(w, μ) + 1) / 2, 0.0, 1.0); 2p * (1 - p))
    if method in (:gls, :naive)
        μ = K \ B
        S = μ * μ' ./ nl
        if method == :gls && correct
            S -= mean(pq(c) for c in eachcol(μ)) .* inv(K)
        end
        return (Γ = Matrix(Symmetric(2S)), p = (μ .+ 1) ./ 2, Q = Q2, iterations = 0, converged = true)
    end
    if method == :ml
        σ̄ = max(mean(pq(c) for c in eachcol(K \ B)), 1e-8)
        Σ0, μ, it, conv = _gamma_em(K, B, _ -> σ̄, tol, maxiter)
    else
        Σ0, μ, it, conv = _gamma_em(K, B, pq, tol, maxiter)
    end
    return (Γ = 2Σ0, p = (μ .+ 1) ./ 2, Q = Q2, iterations = it, converged = conv)
end

# EM for Σ₀ (Garcia-Baccino et al. 2017); `pq(μ)` gives 2p̂q̂ of a locus, or
# a fixed value when it ignores its argument.
function _gamma_em(K, B, pq, tol, maxiter)
    ng, nl = size(B)
    μ = K \ B
    σ² = [max(pq(c), 1e-8) for c in eachcol(μ)]
    Σ0 = Matrix(Symmetric(μ * μ' ./ nl)) + 1e-6I
    conv = false
    it = 0
    P = zeros(ng, ng)
    for outer it = 1:maxiter
        Σi = inv(Symmetric(Σ0))
        acc = zeros(ng, ng)
        for i = 1:nl
            P .= Σi .+ K ./ σ²[i]
            F = cholesky(Symmetric(P))
            μi = F \ (view(B, :, i) ./ σ²[i])
            μ[:, i] = μi
            acc .+= μi * μi' .+ inv(F)
            σ²[i] = max(pq(μi), 1e-8)
        end
        new = Matrix(Symmetric(acc ./ nl))
        conv = maximum(abs, new - Σ0) <= tol * max(1.0, maximum(abs, new))
        Σ0 = new
        conv && break
    end
    return Σ0, μ, it, conv
end

# A₂₂⁻¹X for the ordinary A (unknown parents as base animals) from the
# blocks of the sparse A⁻¹: A²²X − A²¹(A¹¹)⁻¹A¹²X.
function _a22inv_times(s, d, gen, X)
    Ainv = SparseMatrixCSC{Float64,Int}(_ainv((sire = max.(s, 0), dam = max.(d, 0)), false))
    N = size(Ainv, 1)
    isgen = falses(N)
    isgen[gen] .= true
    un = findall(!, isgen)
    out = Ainv[gen, gen] * X
    isempty(un) && return out
    F = cholesky(Symmetric(Ainv[un, un]); check = false)
    issuccess(F) || throw(ArgumentError("the block of A⁻¹ of the animals without genotype is not positive definite"))
    return out - Ainv[gen, un] * (F \ (Ainv[un, gen] * X))
end

# AQ'(M − 1) (n_g × loci) for `gt` loci × animals, in blocks of loci,
# without a Float64 copy of `gt`.
function _gt_cross(AQ, gt; block = 1024)
    nl, n2 = size(gt)
    B = zeros(size(AQ, 2), nl)
    c = vec(sum(AQ; dims = 1))
    buf = zeros(min(block, nl), n2)
    for a = 1:block:nl
        r = a:min(a + block - 1, nl)
        V = view(buf, 1:length(r), :)
        V .= view(gt, r, :)
        B[:, r] = (V * AQ)' .- c
    end
    return B
end
