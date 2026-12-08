# Inbreeding coefficients: algorithms and timings

Scripts behind `nrm_diag` 0.7.14 and its 0.7.16 hybrid (also used by
`ainv`, `nrm`, `nrm(ped, ids)` and `hinv_apy`). Run from the package root with the bench environment:
`julia --project=bench -t T bench/inbreeding/SCRIPT.jl`.

| Script | What it does |
| :--- | :--- |
| `ml1992.jl` | The original Meuwissen and Luo (1992) algorithm (sorted linked list, adjacent full sibs only), and the pedigree simulator used by all scripts |
| `verify.jl` | 0.7.13 heap engine and `ainv` against the dense A; heap against 1992 |
| `ablation.jl` | Where the heap's speed comes from: heap against linked list, full-sib cache, full-sib order |
| `big.jl` | Growth of the 1992 and heap times with pedigree depth (420,000 animals) |
| `methods.jl` | The candidates: Colleau by sire, hybrids, `adaptive`, `adaptive2` (adopted) |
| `compare.jl` | Candidates against the dense A and against each other |
| `benchmark.jl` | The released `nrm_diag` against the 0.7.13 heap and the 1992 algorithm |
| `realped.jl` | The engines on a pedigree file, with checks against diag(A₂₂) |
| `huang2026.jl` | The modified indirect method of Huang et al. (2026), written from the paper |
| `inbreeding-0.7.14.jl` | The 0.7.14 engine, for comparison |
| `hybrid.jl` | 0.7.16 against 0.7.14 and Huang et al. (2026); optionally a pedigree file |

Pedigrees are simulated: discrete generations of `ng` animals (half
male), parents drawn at random from the last `back` generations, `nsire`
sires per generation, 2% of parents unknown. They are not field
pedigrees; the timings are one run each after compilation.

## Methods

With A = LDL′, an offspring of s and d has F = A_sd/2.

- **Meuwissen and Luo (1992):** trace each animal's ancestors from the
  youngest to the oldest, A_ii = Σ_j L_ij² D_j; ancestors in a sorted
  linked list, O(a²) per animal with a ancestors.
- **0.7.13:** the same with a binary heap, O(a log a), and a full-sib
  cache over the whole pedigree. The heap gave 5–17 times; the cache
  5–14% on these pedigrees (`ablation.jl`).
- **Colleau (2002), by sire** (as in Sargolzaei, Iwaisaki and Colleau,
  2005): q = L′e_s by one backward pass, then w = L(Dq) by one forward
  pass, which gives A_sd for every mate d of s at once.
- **0.7.14 (`adaptive2` in `methods.jl`, `_inbreeding_by_sire` in the
  package):** animals in blocks of equal pedigree depth (so every
  ancestor's D is known), grouped by sire. Per sire:
  - backward by a heap trace of the sire's ancestors or a contiguous scan
    of the index range down to its oldest ancestor;
  - forward by Colleau's pass over that range up to the last mate, or by
    a heap trace of each mate, A_sd = Σ_j L_dj D_j L_sj;
  - each choice by estimated cost, from the index of the oldest ancestor
    and an estimated number of ancestors (both O(N) to compute).

  Sires within a block run on the available threads; each sire's sums
  are formed in a fixed order, so the result does not depend on the
  thread count.

## Results (2026-12-08, AMD Ryzen 9 3900X, Julia 1.13.4)

Seconds; ML1992 only where it finished in about a minute (on 20 gen ×
20k it ran for more than 25 min). max|Δ| is between the 0.7.13 heap and
0.7.14.

One thread:

| Pedigree | N | ML1992 | heap (0.7.13) | nrm_diag (0.7.14) | ainv | max\|Δ\| |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 gen × 10k, 500 sires | 110,000 | 8.264 | 0.681 | 0.311 | 0.227 | 0 |
| 20 gen × 5k, 50 sires | 105,000 | 53.505 | 2.975 | 0.126 | 0.126 | 0 |
| 100 gen × 300, 10 sires | 30,300 | 7.197 | 1.245 | 0.047 | 0.048 | 1.7e-14 |
| 200 gen × 100, 5 sires, overlap 2 | 20,100 | 2.997 | 0.799 | 0.066 | 0.066 | 1.4e-14 |
| 10 gen × 5k, 2500 sires | 55,000 | 4.097 | 0.390 | 0.311 | 0.178 | 0 |
| 20 gen × 5k, 2500 sires | 105,000 | — | 22.105 | 4.037 | 3.430 | 0 |
| 30 gen × 2k, every male a sire | 62,000 | — | 15.449 | 2.035 | 1.966 | 8.4e-14 |
| 50 gen × 1k, every male, overlap 3 | 51,000 | — | 11.046 | 2.437 | 2.379 | 4.4e-14 |
| 20 gen × 20k, 400 sires | 420,000 | — | 60.358 | 3.764 | 3.410 | 0 |

Eight threads (nrm_diag and ainv; the other columns are single-threaded):

| Pedigree | N | heap (0.7.13) | nrm_diag (0.7.14) | ainv |
| :--- | ---: | ---: | ---: | ---: |
| 10 gen × 10k, 500 sires | 110,000 | 0.749 | 0.116 | 0.064 |
| 20 gen × 5k, 50 sires | 105,000 | 2.981 | 0.036 | 0.055 |
| 100 gen × 300, 10 sires | 30,300 | 1.303 | 0.045 | 0.047 |
| 200 gen × 100, 5 sires, overlap 2 | 20,100 | 0.796 | 0.061 | 0.066 |
| 10 gen × 5k, 2500 sires | 55,000 | 0.382 | 0.046 | 0.034 |
| 20 gen × 5k, 2500 sires | 105,000 | 22.134 | 0.551 | 0.524 |
| 30 gen × 2k, every male a sire | 62,000 | 15.683 | 0.278 | 0.267 |
| 50 gen × 1k, every male, overlap 3 | 51,000 | 11.363 | 0.330 | 0.323 |
| 20 gen × 20k, 400 sires | 420,000 | 61.127 | 1.135 | 0.972 |

Threads help little where a depth has fewer than 2 × threads sires (the
deep pedigrees with 5–10 sires), which run serially.

## Not yet compared

- Sargolzaei, Iwaisaki and Colleau (2005) as published: only the abstract
  was read (their modification of Colleau reduced its time by 50–89%;
  efficiency depended mostly on the number of sires). 0.7.14 is in the
  same family but its details (pruning by index range and the per-sire
  choice) are ours.
- Tier (1990), VanRaden (1992) and later methods.
- Field pedigrees (deep dairy pedigrees with a few very popular sires).

## 0.7.16: hybrid with Huang et al. (2026)

Huang, Hirama, Baba, Kawakami, Yamazaki and Hagiya (2026, *Genet Sel Evol*
58, doi:10.1186/s12711-026-01035-y) replace the backward substitution by
the row L[s, ·] and evaluate A[n, s] by a memoised recursion,
y[n] = (y[sire n] + y[dam n]) / 2 + D[n] L[s, n], only at the sire's mates
and their ancestors, shared among the mates. 0.7.16 uses it, with two
prunings (y = 0 for animals older than the sire's oldest ancestor, or whose
ancestors are all younger than the sire), in place of the per-mate heap
traces:

- the recursion is used when Σ na[d] over the mates (an upper bound on its
  work) fits a budget of (index range) / 8; otherwise it is tried under the
  budget, and abandoned for the Colleau pass when it runs out, only if at
  most half of the previous depth block's tries ran out (and by every 16th
  sire group). The choice depends only on the pedigree;
- the backward heap trace switches to a contiguous scan mid-way when that
  is cheaper (κ log₂ of the heap size per step), continuing where the heap
  stopped.

`hybrid.jl`, seconds, best of three; the last row is a real pedigree (not
in the repository). All agree to 1e-16.

| Pedigree | N | 0.7.14 | 0.7.16 | Huang | 0.7.14, 8 t | 0.7.16, 8 t | Huang, 8 t |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 gen × 10k, 500 sires | 110,000 | 0.29 | 0.19 | 0.18 | 0.052 | 0.038 | 0.050 |
| 20 gen × 5k, 50 sires | 105,000 | 0.12 | 0.10 | 0.09 | 0.030 | 0.026 | 0.030 |
| 100 gen × 300, 10 sires | 30,300 | 0.043 | 0.052 | 0.090 | 0.048 | 0.055 | 0.097 |
| 200 gen × 100, 5 sires, overlap 2 | 20,100 | 0.058 | 0.077 | 0.171 | 0.067 | 0.082 | 0.164 |
| 10 gen × 5k, 2,500 sires | 55,000 | 0.27 | 0.21 | 0.17 | 0.052 | 0.036 | 0.039 |
| 20 gen × 5k, 2,500 sires | 105,000 | 3.98 | 4.05 | 10.6 | 0.64 | 0.69 | 1.76 |
| 30 gen × 2k, every male a sire | 62,000 | 1.90 | 2.18 | 7.75 | 0.30 | 0.38 | 1.26 |
| 50 gen × 1k, every male, overlap 3 | 51,000 | 2.24 | 2.61 | 10.3 | 0.34 | 0.45 | 1.66 |
| 20 gen × 20k, 400 sires | 420,000 | 3.80 | 3.71 | 3.52 | 1.07 | 0.76 | 0.78 |
| real pedigree | 237,154 | 6.38 | 1.90 | 1.93 | 0.96 | 0.31 | 0.39 |

Huang et al.'s method wins where sires have few mates (as in most field
pedigrees); the Colleau pass of 0.7.14 wins on deep pedigrees where most
males are sires. 0.7.16 is the fastest of the three on 8 threads on the
shallow pedigrees and the real one, and up to 1.35 times slower than 0.7.14
on the deep ones.
