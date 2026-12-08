# Head-to-head: RelationshipMatrices against other programs

`run.sh` runs RelationshipMatrices, inbupgf90 (BLUPF90; Aguilar & Misztal),
visPedigree and nadiv (R) on one pedigree file, one program at a time and
each under its own memory cap, and `compare.jl` checks every output against
RelationshipMatrices:

```sh
INBUPGF90=/path/to/inbupgf90 bench/head-to-head/run.sh PEDFILE OUTDIR 5000 20G
julia --project=bench bench/head-to-head/compare.jl PEDFILE OUTDIR 5000
```

`pregsf90.sh` times preGSf90's A₂₂ (BLUPF90) the same way; see its header
for the libraries it needs. `../inbreeding/hybrid.jl PEDFILE` compares
`nrm_diag` with Huang et al.'s (2026) method.

`PEDFILE` holds `id sire dam`, ids 1:N in row order, parents first, 0 for
unknown. The pedigree used below is real and is not in the repository.

## Results on a real pedigree of 237,154 animals

2026-12-08, AMD Ryzen 9 3900X (12 cores, 32 GB), Julia 1.13.4, R 4.6.2;
RelationshipMatrices 0.7.15 (A₂₂) and 0.7.16 (F), inbupgf90 1.49
(2024-03-25), preGSf90 (2026 build), visPedigree 1.10.1, nadiv 2.18.0. Pedigree: 8,717 founders, 17,626 animals with one
unknown parent, depth up to 38, 14,183 sires, mean F 0.021. Times exclude
reading the file, except inbupgf90 wall time (3.5 s of it is reading).

**Inbreeding of all animals:**

| Program and method | Time | max\|ΔF\| |
| :--- | ---: | ---: |
| RelationshipMatrices 0.7.16 `nrm_diag`, 8 threads | 0.31 s | — |
| RelationshipMatrices 0.7.16 `nrm_diag`, 1 thread | 1.90 s | — |
| Huang et al. (2026), Julia version (`huang2026.jl`), 8 threads | 0.39 s | 1e-16 |
| Huang et al. (2026), Julia version, 1 thread | 1.93 s | 1e-16 |
| RelationshipMatrices 0.7.14 `nrm_diag`, 8 threads | 0.96–1.11 s | 1e-14 |
| RelationshipMatrices 0.7.14 `nrm_diag`, 1 thread | 6.4–6.6 s | 1e-14 |
| visPedigree `pedmat(method = "f")` | 9.0 s | 1e-15 |
| inbupgf90 `--method 2` (recursive, in memory) | 66.7 s, 4.8 GB | 5e-8 |
| inbupgf90 `--method 3` (Meuwissen & Luo) | 177 s | 5e-8 |
| inbupgf90 `--method 1` (recursive) | not done in 30 min | |
| nadiv `makeAinv` | not done in 25 min | |

inbupgf90 writes F with 7 decimals. A-inverse: RelationshipMatrices `ainv`
1.07 s (8 threads), 6.5 s (1 thread); visPedigree `pedmat(method = "Ainv")`
9.3 s.

**A22 of the youngest animals** (memory cap 20 GB per run):

| Program | 1,000 animals | 5,000 animals |
| :--- | ---: | ---: |
| RelationshipMatrices `nrm(ped, ids)`, 8 threads | 0.36 s | 0.82 s, 0.6 GB |
| RelationshipMatrices `nrm(ped, ids)`, 1 thread | 1.13 s | 4.1 s, 0.5 GB |
| preGSf90 (Colleau, OpenMP), 8 threads | | 0.94 s |
| preGSf90 (Colleau, OpenMP), 1 thread | | 6.07 s |
| visPedigree `pedprod`, all columns in one call | 23.9 s | cannot run in 32 GB |
| visPedigree `pedprod`, blocks of 500 columns | | 154 s, 4.2 GB |
| inbupgf90 `--method 2 --nrmcoeff_list` | 112 s, 9.5 GB | cannot run in 32 GB |

visPedigree agrees to 5e-15; inbupgf90 writes three decimals and agrees to
5e-4. For 20,000 animals RelationshipMatrices took 3.4 s on 8 threads and
14.8 s on one (3.3 GB), preGSf90 5.6 s and 41.0 s; visPedigree in one call (about 76 GB) and inbupgf90
cannot run in 32 GB.

Notes:

- inbupgf90 `--nrmcoeff_list` gave no output with `--method 3`
  ("sparse_hashm not ready"), did not finish in 10 min with `--method 1`,
  and with `--method 2` reached the 20 GB cap at 5,000 animals after
  5.5 min (38 GB virtual, 23% of the pairs written).
- The block-wise visPedigree A22 is this benchmark's workaround (indicator
  columns in blocks, keeping only the rows of the requested animals), not a
  function of the package.
- The R timings for F, A-inverse and 1,000 animals ran next to the
  single-threaded inbupgf90 `--method 1` job; the 5,000-animal runs ran
  alone.
