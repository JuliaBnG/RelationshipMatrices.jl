# Changelog

All notable changes to `RelationshipMatrices.jl` will be documented in this file.

## [v0.7.22] - 2026-12-29

### Changed
- The APY setup of `hinv_apy` and `hinv_apy_operator` computes the core
  rows of A22 (Colleau's passes) 2.1–3.6 times faster. Results are
  identical.
  - Each thread keeps its work vectors instead of allocating three
    vectors of the pedigree's length per core animal, and starts the
    backward pass at the core animal instead of the last animal.
  - The rows are collected 32 at a time per thread and written as
    contiguous blocks of the column-major output, instead of one row
    (stride n_c) at a time.
  - Each column gets the same operations in the same order as before.
  - In simulated herds (8 threads), 229,026 animals with 48,000 genotyped
    and 13,566 in the core took 1.8 s instead of 6.5 s; 430,626 animals
    with 132,000 genotyped and 13,558 in the core took 7.6 s instead of
    16.1 s.

## [v0.7.21] - 2026-12-26

### Changed
- The APY setup of `hinv_apy` and `hinv_apy_operator` computes the core
  rows of G about twice as fast for `method = :vanraden1`. Results do not
  change beyond Float64 rounding.
  - With W = Z − 2q1′, the product Wc′W is formed as the single-precision
    product Zc′Z of the 0/1/2 dosages plus centring terms computed in
    Float64. Every partial sum of Zc′Z is an integer of at most 4m < 2²⁴,
    so the Float32 product is exact in any order of summation.
  - Columns go in panels of 4,096 animals, so the work space no longer
    grows with the number of genotyped animals.
  - `:vanraden2`, and panels of 2²² loci or more, keep the Float64 code.
  - In an ssGBLUP simulation (48,000 genotyped, 13,566 in the core,
    50,000 loci, 8 threads), the core rows took 68 s instead of 136 s and
    `hinv_apy_operator` 115 s instead of 183 s. G differed from the
    Float64 path by at most 3e-15, its diagonal by 2e-13.

## [v0.7.20] - 2026-12-25

### Added
- `hinv_apy_operator(...; dense_eltype = Float32)` stores the two dense
  blocks of `HinvAPYOperator`, G*_cc⁻¹ and P, in single precision. The
  default stays `Float64`, and its results do not change.
  - The blocks are computed in Float64 and rounded once. The products
    widen each element and sum in Float64, so the operator stays exactly
    linear and symmetric. It is the H⁻¹ of a G*⁻¹ (APY) perturbed by about
    6e-8 (relative) in each element. The diagonal comes from the Float64
    matrices.
  - In an ssGBLUP simulation (four years of yearly evaluations, ten systems
    solved together), the PCG solves took 15–27 % less time with the same
    iterations, and accuracies were within 7.5e-8 of Float64. The two
    blocks take half the memory.
  - `HinvAPYOperator` gains a second type parameter, the element type of
    the dense blocks.

## [v0.7.19] - 2026-12-24

### Changed
- `HinvAPYOperator` is faster: about half the time per product.
  - It stores the explicit inverse of G*_cc (field `Gcci`), which the build
    already computed for the diagonal, instead of its Cholesky factor (field
    `Fcc`, removed). Build time and memory do not change.
  - `mul!` uses threaded dense kernels (Julia threads) for P'x, Pu and
    G*_cc⁻¹x instead of BLAS `gemv`. BLAS `gemv` 'T' on the tall P was the
    slow step.
  - With 13,576 core and 34,424 noncore animals on 8 threads, a product takes
    0.216 s instead of 0.399 s. In an ssGBLUP simulation (four years of
    yearly evaluations), the PCG solves took 48–53 % less time.
  - Results are equal to rounding.

## [v0.7.18] - 2026-12-15

### Added
- `fgla`, `segregation_indicators` and `founder_alleles`: the IBD
  relationship matrix Gla from pedigree and SNP genotypes by linkage
  analysis (FGla; Meuwissen, Yu and Berg 2025, Genet Sel Evol).
  - Heterozygotes are phased from homozygous genotyped parents. A gamete
    gets an indicator where its parent is a phased heterozygote.
  - Indicators are filled in along the chromosome by the Viterbi path. The
    error rate is 0.05, and switches have probability 1 cM per Mb. Gametes
    with more than 10 switches are reset to unknown.
  - Founder alleles are traced back through the indicators. Where an
    indicator is unknown, the parent's gamete is drawn at random, once per
    gamete and SNP. `irm` of the labels is Gla.
  - One chromosome at a time. Input is matrices; there is no file I/O.
- Written from the method and from Theo Meuwissen's FGla.jl
  (github.com/theomeuwissen/FGla), whose steps, constants and order of
  random draws it follows.
  - The Viterbi probabilities are rescaled by powers of 2, so long
    chromosomes cannot underflow. Results are otherwise unchanged.
  - On the FGla example (4,615 animals, 1,488 SNPs), the indicators are
    identical. With the same seed, Gla and F of the 100 listed animals agree
    with FGla.jl's Float32 output to 6e-8 (two seeds).
  - The indicators for 4,615 animals take 0.10 s once compiled (4
    threads). End to end, including startup and file reading, the example
    takes 4.5 s, against 17 s for FGla.jl.
- `Random` is now a dependency (standard library).

## [v0.7.17] - 2026-12-15

### Added
- `yob` keyword of `nrm`, `nrm(ped, ids)` and `nrm_diag`, and
  `vanraden_fbar`: unknown parents under VanRaden's (1992) assumption, as in
  Aguilar and Misztal (2008, J Dairy Sci 91:1669) and `inbupgf90 --yob`.
  - An unknown parent of an animal born in year y is related to every other
    animal by 2F̄_y, where F̄_y is the mean inbreeding of the animals of that
    year with both parents known (0 if there are none).
  - Animals with an unknown parent then have F = F̄_y, and they are related
    to all others.
  - The means depend on the inbreeding they imply. Everything is affine in
    them, so the fixed point is solved exactly; `inbupgf90` iterates
    `--niter` rounds, 1 by default.
- Engine: with L = I − P, L A L′ is the usual diagonal plus a term of rank at
  most the number of years.
  - A[ids, ids] is the Colleau subset engine with modified Mendelian
    sampling variances, plus that low-rank term.
  - F comes from ancestor tracing (Meuwissen and Luo 1992), with every
    quantity affine in the yearly means. The tuned `nrm_diag` engine is not
    used.
  - Simulated pedigrees of 10⁵ and 2·10⁵ animals: F̄ in 0.09 and 2.0 s;
    A₂₂ of 2,000 animals in 0.15 and 2.1 s (one thread).
- Validation: F agrees with `inbupgf90` 1.49 (`--yob --niter 20`) to its
  7-decimal output on a simulated pedigree of 1,200 animals, 25 % of
  parents unknown. A agrees with the tabular recursion to rounding.
  GENCONT-2's `Amatrix vanraden` could not be used: it did not finish,
  even on a 12-animal pedigree.

## [v0.7.16] - 2026-12-08

### Changed
- `nrm_diag` (and so `ainv`, `nrm`, `hinv_apy` and `nrm(ped, ids)`, which use
  it) adds the memoised forward recursion of Huang et al. (2026, Genet Sel
  Evol 58, doi:10.1186/s12711-026-01035-y) to the by-sire engine of 0.7.14:
  per sire, A[s, d] for all mates is evaluated only at the mates and their
  ancestors (shared among the mates, with two prunings) or, when that would
  cost more, by the Colleau forward pass. The recursion replaces the
  per-mate heap traces. The backward heap trace now switches to a
  contiguous scan mid-way when that becomes cheaper, without repeating work.
  The choice of the recursion is guaranteed by an upper bound or learned
  from the previous depth block; it depends only on the pedigree, so results
  still do not depend on the number of threads.
  - Real pedigree of 237,154 animals: 6.4 s → 1.9 s on one thread, 0.96 s →
    0.31 s on 8 threads (Huang et al.'s method alone, in Julia: 1.9 s and
    0.39 s).
  - Simulated pedigrees of 2·10⁴–4·10⁵ animals: up to 1.5 times faster;
    deep pedigrees (30–200 generations) up to 1.35 times slower than 0.7.15,
    and 2–4 times faster than Huang et al.'s method alone.
  - Work arrays take about 17 bytes per animal and thread (was 25).
- `bench/inbreeding/huang2026.jl`: Huang et al.'s method written from the
  paper, for comparison.

## [v0.7.15] - 2026-12-08

### Changed
- `nrm(ped, ids)` (A₂₂, also used by `hinv` without metafounders) prunes the
  pedigree to `ids` and their ancestors and computes the columns in blocks
  that share one backward and one forward pass, with no allocation inside
  the passes and passes limited to the reachable index range. The block size
  (1–16) keeps each task's work array within about 6 MiB, because the passes
  are bound by memory traffic.
  - On a real pedigree of 237,154 animals, A₂₂ of 20,000 animals: 2.2–3.4 s
    on 8 threads (4–6 times faster than 0.7.14) and 12–15 s on one (2–2.5
    times); 3.3 GB allocated (the result is 3.2 GB) instead of 117 GB.
  - The result is exactly symmetric (0.7.14 differed from its transpose by up
    to one rounding step) and equals 0.7.14 to rounding (≤ 4.4e-16).
- The 0.7.14 engine is kept as the internal `_nrm_subset_colleau`, for the
  tests and `bench/nrm-subset.jl`.

## [v0.7.14] - 2026-12-08

### Changed
- `nrm_diag` (and so `ainv`, `nrm` and `hinv_apy`, which use it for the
  inbreeding coefficients) computes F one sire at a time: Colleau's
  (2002) indirect method, by sire as in Sargolzaei, Iwaisaki and Colleau
  (2005), combined with the Meuwissen and Luo (1992) ancestor trace. Per
  sire, the backward and forward passes are each chosen by estimated
  cost. Sires of one pedigree depth run on the available threads; the
  result does not depend on the thread count.
  - On simulated pedigrees of 2·10⁴–4·10⁵ animals: 1.3–27 times faster
    than 0.7.13 on one thread, and up to 83 times on 8 threads (420,000
    animals: 60 s → 3.8 s on one thread, 1.1 s on 8).
  - Results equal 0.7.13 and `diag(nrm(ped))` to rounding (≤ 1e-13).
  - Work arrays take about 25 bytes per animal and thread.

### Fixed
- The `nrm_diag` docstring said the computation was threaded with
  memoization; up to 0.7.13 it was single-threaded (Meuwissen and Luo
  with a binary heap and a full-sib cache).

### Added
- `bench/inbreeding/`: the original Meuwissen and Luo (1992), the
  candidates compared, and the timings (`README.md` there).
- Tests of `nrm_diag` against the dense A and the 0.7.13 engine
  (`test/inbreeding.jl`), including selfing and full sibs out of order.

## [v0.7.13] - 2026-12-06

### Added
- `hinv_apy_operator(…)` → `HinvAPYOperator`: the `H⁻¹` of `hinv_apy`, with
  the same arguments and numbers, as a matrix-free operator for iterative
  solvers (roadmap Decision 14, step 1).
  - It stores `A⁻¹`, the Cholesky factor of `G*_cc`, `P = G*_cc⁻¹G*_cn`,
    `M⁻¹`, and the blocks of `A⁻¹` with a sparse Cholesky factor of
    `A¹¹`. It does not store the `n_c² + 2n_cn_n` nonzeros of the APY
    block, nor `A₂₂⁻¹`.
  - It supports `mul!(y, H, x)` and `H * x` (vectors or matrices; the
    sparse products are threaded), `diag(H)`, `size` and `eltype`.
  - Metafounders work as in `hinv_apy`.
  - `diag = :approx` (default) uses diag(A²²) on the genotyped rows in
    place of diag(A₂₂⁻¹). It affects only the preconditioner. `:exact`
    computes it from the sparse `L₁₁⁻¹A¹²`, which costs time when the
    factor of `A¹¹` has much fill.

### Changed
- `hinv_apy` and the operator share one setup step. The results of
  `hinv_apy` are unchanged.

### Validation
- Products with vectors and matrices, and the diagonal (`:exact`),
  equal `hinv_apy(…)` to 1e-10 relative. Checked with blending, tuning,
  τ/ω, both codings, a full and a reduced core, metafounders, and every
  animal genotyped.
- NSG year 0 (N = 142 626, n₂ = 12 000, 50 000 loci, core 3 000,
  δ = 0.05; svr, 16 threads):

  | | Explicit `hinv_apy` | Operator |
  |---|---|---|
  | build | 41 s, 145 M nonzeros | 12.8 s |
  | peak memory | 15.9 GiB | 4.5 GiB |
  | product | | 0.027 s |

  A single-step solution with the operator equals the explicit one to
  8.4e-12. All ten PBLUP and direct–maternal systems converge to 1e-8 in
  47–331 PCG iterations (Breeding 0.7.4).
- Synthetic random-mating pedigree (N = 122 000, n₂ = 40 000, n_c = 5 000,
  50 000 loci; amd, 16 threads, 93 GB):
  - the explicit `hinv_apy` was killed for lack of memory after
    2 h 18 min, at 96.6 GB;
  - the operator built in 42 s (`diag = :approx`), with P at 1.4 GB, and
    took 0.15 s per product (0.23 s with two right-hand sides);
  - its factor of `A¹¹` has 90 M nonzeros, which is why `:exact` took
    571 s.

## [v0.7.12] - 2026-12-06

### Added
- `gamma_hat(ped, gt, genotyped_ids; method = :ml)`: the metafounder
  relationships `Γ̂` estimated from genotypes (loci × animals, as in `grm`)
  and the pedigree (Garcia-Baccino et al., 2017), on the scale of `G05`.
  The model is the genetic-group model `m_i − 1 = Qμ̃_i + Wu_i`, with `Q`
  from `group_contributions` and `A₂₂⁻¹Q` from the blocks of the sparse
  `A⁻¹`, so no `n₂ × n₂` matrix is formed. `Γ̂ = 2Σ̂₀`, with `Σ̂₀` the
  second moments of `μ̃_i = 2p_i − 1` about `p = 0.5`; this is what `G05`
  measures, whatever the coding of the reference alleles.
  - `:ml` (default): maximum likelihood by EM, with one variance of gene
    content for all loci (the mean `2p̂q̂`).
  - `:ml_locus`: the EM as published, with `2p̂_iq̂_i` per locus. It is
    biased upwards (about +0.014 at γ ≈ 0.55), because weighting by
    `1/2p_iq_i` favours loci with extreme frequencies. It is kept for
    comparison.
  - `:gls`: one solve, and by default (`correct = true`) corrected for the
    sampling variance of `μ̂_i`.
  - `:naive`: ignores the pedigree, for comparison.
- `hinv_apy(…; metafounders = Γ)`: the APY `H⁻¹` with `(A^Γ)⁻¹`, under the
  same contract as `hinv`. `G` must be `G05`, `tune` is not allowed, and
  the result has `N + n_g` rows.

### Validation
- With no pedigree, GLS equals the naïve estimator. The EM fixed point
  is the maximum of the marginal likelihood (checked by a grid, and by
  the score). The sparse `A₂₂⁻¹Q` equals the dense product.
- Gene dropping at unlinked loci, 300 replicates. One population (3000
  loci, 600 genotyped animals in generations 4–6, true γ = 0.546):

  | Method | Bias | z |
  |---|---|---|
  | naïve | +0.023 | |
  | GLS uncorrected | +0.020 | |
  | per-locus ML | +0.014 | |
  | GLS corrected | 0.000 | −0.0 |
  | ML | 0.000 | −0.0 |

  RMSE is 0.003 for GLS corrected and for ML.
- Two populations with crosses: bias at most 0.0009, or 0.14 % of γ_BB
  (z = −4.3). This comes from the genetic-group approximation, which uses
  one `2pq` for both breeds.
- `hinv_apy(…; metafounders)` equals `hinv(…; metafounders)`, both with
  every genotyped animal in the core and with a reduced core, with and
  without blending.

## [v0.7.11] - 2026-12-06

### Added
- Metafounders (C4; Legarra et al., 2015), for a given metafounder
  relationship matrix `Γ`:
  - `ainv_mf(ped, Γ)`: sparse `(A^Γ)⁻¹` of size `(N + n_g)`, with the
    pedigree coding of `ainv_upg` (unknown parent from metafounder `g`
    coded `-g`, metafounder `g` at row `N + g`). Henderson's rules with
    every parent known and `Γ⁻¹` on the metafounder block; the inbreeding
    coefficients through `Γ` come from the algorithm of Meuwissen and Luo
    (1992) extended to metafounders.
  - `nrm_mf(ped, Γ)`: dense `A^Γ` by the tabular method (small pedigrees
    and checks).
  - `hinv(…; metafounders = Γ)`: `H⁻¹` with `(A^Γ)⁻¹` and `A₂₂^Γ`
    (columns of `A^Γ` from a sparse Cholesky factor of `(A^Γ)⁻¹`), of
    size `N + n_g`. `G` must be on the scale of `Γ` (`G05`, all allele
    frequencies 0.5); this is documented, as it cannot be checked, and
    `tune = true` is not allowed with `Γ`.
- Validated on random pedigrees with 1–3 metafounders against the
  explicit `A^Γ`, its inverse, the explicit `H⁻¹(Γ)`, and the closed form
  of `H` (Legarra et al., 2009), whose genotyped block is `G*`.

### Breaking changes
- None. `hinv` without `metafounders` is unchanged.

## [v0.7.10] - 2026-12-06

### Added
- Missing genotypes (D1): `grm` takes a `Union{Int8, Missing}` dosage
  matrix and handles `missing` by mean imputation. Allele frequencies come
  from the non-missing dosages; a missing dosage is coded 0 after
  centring (`:vanraden1`, `:vanraden2`) and 0 for `:dominance` (its
  Hardy–Weinberg expectation), so `G` stays positive semi-definite; the
  scale is over all loci used. A `callrate` keyword leaves out loci with a
  lower proportion of calls. Animals are never dropped: `keep_animals(gt;
  callrate)` returns the indices of the animals to keep. The docstring
  documents the shrinkage of `G` for animals with many missing loci. A
  `Union{Int8, Missing}` matrix without missing values gives results
  identical (`==`) to the `Int8` method, which is unchanged (dosages
  outside `0:2` still throw).

### Breaking changes
- None.

## [v0.7.9] - 2026-11-29

### Changed
- Packed `grm(H; loci)` (and `grm(H, ls::LocusSet)`) now compacts the
  selected polymorphic loci into `cld(n_kept, 64)` contiguous `UInt64`
  words before the pairwise popcount kernel and computes sample allele
  frequencies only at `loci`, so cost scales with `length(loci)` rather
  than `nlc` (8.3x faster and 10x less allocation for 50k of 1M loci).
  Results are identical to subsetting `H` to `loci`.

## [v0.7.8] - 2026-11-29

### Changed
- `ainv` now assembles `SparseMatrixCSC{Float64, Int32}` directly in three
  passes (column counts, scatter with direct diagonal accumulation, and
  in-place per-column stable sort and merge) instead of building COO
  triplets and calling `sparse(I, J, V)`. Values are bit-for-bit identical
  (`==`) to the previous implementation under Henderson's rules.

## [v0.7.7] - 2026-11-18

### Added
- Dense `grm` locus filters (roadmap A7): `grm(gt, p)`, `grm(gt)` and
  `grm(alleles::AbstractMatrix{<:Unsigned})` take `maf` (loci with
  `min(p, 1 - p) < maf` are left out, `p` the given or estimated
  frequencies) and `loci` (a panel of rows of `gt`), as the `Haplotype`
  methods of the BnGStructs extension already did. The filters select
  the loci the blocked kernel visits; no genotype copy is made. Every
  method (`:vanraden1`, `:vanraden2`, `:dominance`).
- `hinv_apy` takes the same `maf` and `loci`.

### Changed
- A `loci` index outside `1:nlc` is an `ArgumentError` in the
  `Haplotype` methods too; it used to be ignored silently.

## [v0.7.6] - 2026-11-18

### Changed
- Pedigrees are any Tables.jl table: a `DataFrame` as before, a
  `NamedTuple` of vectors (`(sire = s, dam = d)`), a row table, a
  `CSV.File`, …; columns are read through `Tables.columns`. DataFrames is
  no longer a dependency (Tables.jl is), so it is not loaded with the
  package: `using RelationshipMatrices` takes 0.23 s instead of 0.67 s.
  Calls with a `DataFrame` are unchanged.
- `renumber(table)` returns a table of the type it is given (a
  `DataFrame` for a `DataFrame`, a `NamedTuple` for a `NamedTuple`), via
  `Tables.materializer`.
- The sire and dam vector methods wrap the vectors in a `NamedTuple`
  instead of a `DataFrame` (no copy either way).
- A pedigree argument that is not a table is an `ArgumentError` naming
  the accepted forms.

## [v0.7.5] - 2026-11-18

### Added
- `hinv_apy(ped, gt, p, genotyped_ids, core; method, delta, tau,
  omega, tune)`: ``H^{-1}`` with the APY inverse of ``G`` computed from
  the genotypes, without any ``n_2 \times n_2`` matrix. It forms ``G``
  and ``A_{22}`` only in the core rows and on the diagonal (``A_{22}`` by
  Colleau's algorithm), the means that `tune` needs from sums, the APY
  inverse sparse, and ``A_{22}^{-1}`` exactly as the Schur complement of
  the sparse ``A^{-1}`` over the animals without genotype (Strandén and
  Mäntysaari 2014), through a sparse Cholesky factor. Equal to
  `hinv(ped, grm(gt, p; method), genotyped_ids; core, …)` to rounding.
  Memory grows with ``n_c n_2`` and the nonzeros of ``H^{-1}``. On a
  pedigree of 20,000 animals with 10,000 genotyped, 2,000 core animals
  and 5,000 loci (8 threads): 11.4 s against 16.2 s for `grm` and the
  dense `hinv`, 38.7 million nonzeros against 100 million.

### Changed
- `apy_ginv` assembles its result from blocks with preallocated
  triplets (same values).

## [v0.7.4] - 2026-11-18

### Added
- `renumber(ped::DataFrame; id, sire, dam, label, unknown)`: the
  `DataFrame` method of `renumber`. It returns the table renumbered
  `1:N`, parents first (`id`, `sire`, `dam` as the new numbers, `label`
  the original label), with every other column carried along with its
  animal; parents without a row are added as founders with `missing`
  records. Records stay aligned with their animals however the input
  was ordered.

### Changed
- The docstrings of `ainv` and `validate_pedigree` point to `renumber`
  for pedigrees with arbitrary labels or unsorted rows, instead of
  leaving the recoding to the user.

## [v0.7.3] - 2026-11-17

### Changed
- Compat: BnGStructs 0.4 for the extension (no change in
  RelationshipMatrices; BnGStructs 0.4 removed `Species.nid` and
  `aTrait.QTL`, which it does not use).

## [v0.7.2] - 2026-11-17

### Fixed
- `irm(segs; min_len)` and `segment_inbreeding(segs; min_len)` applied
  `min_len` to runs of one founder label. Two haplotypes that switch
  founder at the same base inherited that junction from a common
  ancestor, so the stretch is one IBD segment; shared runs are now merged
  across founder labels (never across a chromosome end), the autozygous
  segments that runs of homozygosity estimate. Results without `min_len`
  are unchanged. Found by comparing with `froh` in a pedigree with few
  founders, where such junctions are common (correlation 0.85 before, >
  0.99 after).

### Added
- Runs of homozygosity (roadmap Track B3): `roh(alleles, pos,
  chromosomes; min_len, min_snps, max_het)` on phased alleles (e.g.
  `Haplotype.gt`), runs measured as the span of their outer loci, never
  crossing a chromosome end and never overlapping; `froh` the summed
  run length over the genome length.

### Validation
- Hand-checked runs (thresholds, heterozygous loci absorbed, chromosome
  ends). Against the autozygosity of founder segments (80 individuals, 8
  founders, 2000-base marker spacing): within a few marker intervals per
  run end, with a margin for segments near `min_len`; correlation > 0.99.

## [v0.7.1] - 2026-11-16

### Added
- Segment-level IBD (roadmap Track B1–B2):
  - `Meioses`: the meioses that formed the non-founder haplotypes, per
    gamete the parent, the haplotype it became, the starting phase per
    chromosome and the crossover positions (a crossover at base `x` keeps
    bases `≤ x` and switches from `x + 1`, the convention of BnGsim's
    `make_progeny!`, whose `MeiosisRecord` holds these fields).
  - `founder_segments(sire, dam, meioses, chromosomes)` → `HaplotypeSegments`:
    the founder haplotype of every base of every haplotype, as maximal
    runs (closed base intervals that never cross a chromosome end).
  - `irm(segs::HaplotypeSegments; ids, min_len)`: the realized IBD
    relationship matrix on the scale of `A`, exactly the locus-level `irm`
    with a locus at every base; `min_len` counts only shared runs of at
    least that many bases. `segment_inbreeding(segs)`.

### Validation
- Equal to the locus-level `irm` with a locus at every base (30
  individuals, inbreeding, three chromosomes).
- E[R] = A for full and half sibs, an inbred offspring and a cross
  between lines, 2000 replicates of Haldane meioses: all 45 entries within
  4.5 s.e.
- The variance of realized half- and full-sib relationships against its
  exact value under Haldane's map (the sharing of a parent's haplotypes by
  two gametes is a two-state chain switching at rate 2 per Morgan):
  within 4 s.e. of the sample variance.

## [v0.7.0] - 2026-11-14

### Changed
- `hinv` inverts `G*` and `A₂₂` through their Cholesky factors and throws
  an `ArgumentError` naming the matrix when one is not positive definite,
  including a `G` that is singular only up to rounding (a VanRaden `G`
  centred on the sample frequencies). It used to return the general
  inverse of whatever it was given. The result is exactly symmetric.
- `nrm_diag`, and with it `ainv` and `nrm(ped, ids)`, compute inbreeding
  by the algorithm of Meuwissen and Luo (1992), with full sibs sharing one
  computation. Values are identical to v0.6 on the test pedigrees. On a
  simulated pedigree of 100 000 animals (10 generations) `ainv` went from
  5.4 s to 0.29 s; 1 000 000 animals take 3.3 s (Ryzen 9 3900X, one run).

### Added
- `hinv(...; tau, omega, tune, core)`: scaling of the genomic and pedigree
  parts (Tsuruta et al., 2011), tuning of `G` to `A₂₂` in the same call,
  and the APY inverse for a core subset.
- `renumber(id, sire, dam)`: recode a pedigree with arbitrary labels to
  `1:N` with parents first, adding parents without a record as founders;
  duplicates and cycles are errors.
- Methods on plain sire and dam vectors: `ainv(sire, dam)`, `nrm`,
  `nrm_diag`, `hinv`, `kinship`, `validate_pedigree`.

## [v0.6.2] - not registered

Released as part of v0.7.0.

### Changed
- `ainv`, `nrm(ped, ids)` and `hinv` validate the pedigree once per
  call. `hinv` used to validate it five times and `ainv` twice.
- `ainv(ped; verbose = true)` reports progress with `@info` instead of
  printing to `stdout`.
- Compat entries for the standard libraries; the tests run Aqua.jl.
- The BnGStructs extension works with BnGStructs 0.2 and 0.3.
- The roadmap page describes the package as of this release.

## [v0.6.0] - 2026-10-08

Minor version bump: under Julia's semantic versioning for 0.x releases,
0.5 → 0.6 is a breaking boundary. No existing function changes
signature or result, but ten names are newly exported and may clash
with names in downstream code, so dependants opt in through `compat`.

### Added
- `ainv_upg`: A⁻¹ with unknown parent groups (QP transformation),
  groups coded `-g` in `:sire`/`:dam`.
- `group_contributions`: group contribution matrix Q = TQ*.
- `ainv_smgs`: sire–maternal-grandsire A⁻¹ with groups, as used in
  sire models and MACE.
- `tune_grm`: tune G to the pedigree base of A₂₂ (Chen et al., 2011;
  Christensen et al., 2012), for use with `hinv`.
- `apy_ginv`: G⁻¹ by the APY algorithm (Misztal et al., 2014).
- `drm`: pedigree dominance relationship matrix (Cockerham, 1954).
- `epistatic_grm`: Hadamard-product epistatic relationship matrices.
- `partial_nrm`, `breed_composition`, `segregation_coefficients`:
  breed-specific partial relationship matrices for multibreed and
  breed-of-origin models (García-Cortés and Toro, 2006; Christensen et
  al., 2014).
- Tests for all of the above, including the identity
  A⁻¹ₙₙQ + A⁻¹ₙₚ = 0, inv(A⁻¹_SMGS) = TDT′, exact APY inverse with a
  full core, and `partial_nrm(ped, ones(N)) == nrm(ped)`; values of
  Mrode and Pocrnic (2023), Chapters 4, 6, 12, 13 and 14.

## [v0.5.0] - 2026-10-07

### Changed
- **Breaking:** `grm(gt, p)` throws an `ArgumentError` when any dosage
  lies outside `0:2`. Missing codes such as `-1` or `9` previously gave
  a silently wrong matrix.
- The haplotype `grm` is now exactly symmetric; `G[i, j]` and `G[j, i]`
  could previously differ in the last bit.

### Performance
- Dense `grm` (VanRaden 1, VanRaden 2, dominance) shares one kernel that
  codes dosages one block of loci at a time and accumulates with
  `BLAS.syrk!`, so memory is `G` plus one block buffer. A boxed closure
  capture is removed. At 20k loci × 5k individuals on 8 threads:
  VanRaden 1 7.4 s / 7.8 GiB → 1.5 s / 0.25 GiB, dominance 5.2 s /
  8.5 GiB → 1.6 s / 0.25 GiB, VanRaden 2 1.7 GiB → 0.25 GiB.
- `irm` and the haplotype `grm` iterate the upper triangle in
  cache-sized tiles, balancing work across threads. The haplotype `grm`
  also fuses normalization and blending into the pair loop and threads
  allele-frequency counting. At 2k loci × 4k individuals on 8 threads:
  `irm` 2.76 s → 0.87 s, haplotype `grm` 0.22 s → 0.06 s.

### Added
- `bench/grm_regression.jl` and `bench/triangular_regression.jl`
  regression benchmarks, which exit non-zero on wrong results,
  allocation above budget, or poor parallel efficiency.

## [v0.4.1] - 2026-09-29

### Documentation
- Added complete docstrings for public relationship-matrix APIs, their aliases,
  inputs, return values, and error conditions.
- Expanded the package overview and examples with pedigree preparation,
  validation, genomic relationship models, and realized IBD workflows.

## [v0.4.0] - 2026-08-17

### Added
- `irm` / `irm_locus` for realized locus-level IBD relationships from unique
  founder-allele labels.
- `grm` dispatch for unsigned encoded founder alleles, decoding the observed
  SNP allele from bit 0.

## [v0.3.0] - 2026-08-17

### Added
- `nrm(ped, ids)` extracts a pedigree relationship submatrix using
  Colleau's indirect algorithm.
- `hinv(ped, G, genotyped_ids)` builds the single-step GBLUP inverse
  relationship matrix, with optional blending.
- GRM VanRaden Method 2 and dominance relationship models.

## [v0.2.0] - 2026-08-17

### Added
- **Bit-Parallel Genomic Relationship Matrix (GRM)**:
  - Direct calculation of GRM from `BnGStructs.Haplotype` and `BnGStructs.Genotype` via `RelationshipMatricesBnGStructsExt` extension.
  - Implements 4-way CPU hardware popcount per pair.
  - Native support for `LocusSet` panel filtering, `VariantMap` frequency ingestion, and `maf` thresholding.
- **Pedigree Validation**:
  - Added `validate_pedigree(ped; strict=true)` to check parent ordering, bounds, non-self-parenting, and required columns.
- **Pairwise Kinship**:
  - Exported and implemented `kinship(ped, i, j)` and multi-threaded `kinship(ped, pairs)`.
- **Float Type Keyword**:
  - `nrm(ped; T=Float64)` and `grm(gt; T=Float64)` now explicitly accept element type `T`.

### Optimized
- **Contiguous GRM Loop**:
  - Eliminated nested `SubArray` column allocations in the pairwise loop.
- **Henderson's 1-Pass Direct Inversion (`ainv`)**:
  - Replaced two-stage $L_i' D_i L_i$ matrix multiplication with direct $3 \times 3$ triplet accumulation into preallocated sparse arrays.
- **Pedigree Indexing**:
  - Replaced row-slice allocations with direct scalar indexing in recursive kinship.

### Fixed
- **`Ainv` Integer Overflow**:
  - Fixed `Int8`/`Int16` index overflow in `ainv` on medium pedigrees ($43 \le nid \le 32{,}767$).
- **Exported `kinship` MethodError**:
  - Added live methods backing the exported `kinship` function.
