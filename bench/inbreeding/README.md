# Inbreeding coefficients: algorithms and timings

Scripts behind `nrm_diag` 0.7.14 (also used by `ainv`, `nrm` and
`hinv_apy`). Run from the package root with the bench environment:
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
