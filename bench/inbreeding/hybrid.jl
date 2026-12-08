# nrm_diag (0.7.16 hybrid) against the 0.7.14 engine and Huang et al.'s
# (2026) method, on the simulated pedigrees and, if given, a pedigree file.
#   julia --project=bench -t T bench/inbreeding/hybrid.jl [PEDFILE]
# PEDFILE: `id sire dam`, ids 1:N in row order, parents first, 0 unknown.
using RelationshipMatrices, Random, Printf
include(joinpath(@__DIR__, "ml1992.jl")); include(joinpath(@__DIR__, "huang2026.jl"))
module Old
    using RelationshipMatrices: _heap_push!, _heap_pop!
    include(joinpath(@__DIR__, "inbreeding-0.7.14.jl"))
end
cases = [("10 gen × 10k, 500 sires", 10, 10_000, 1, 500), ("20 gen × 5k, 50 sires", 20, 5_000, 1, 50),
  ("100 gen × 300, 10 sires", 100, 300, 1, 10), ("200 gen × 100, 5 sires, ov 2", 200, 100, 2, 5),
  ("10 gen × 5k, 2500 sires", 10, 5_000, 1, 2_500), ("20 gen × 5k, 2500 sires", 20, 5_000, 1, 2_500),
  ("30 gen × 2k, every male", 30, 2_000, 1, 2_000), ("50 gen × 1k, every male, ov 3", 50, 1_000, 3, 1_000),
  ("20 gen × 20k, 400 sires", 20, 20_000, 1, 400)]
peds = [(lab, pedigree(g, n; back = b, nsire = ns, rng = Xoshiro(7))) for (lab, g, n, b, ns) in cases]
if !isempty(ARGS)
    rows = [parse.(Int, split(l)) for l in eachline(ARGS[1]) if !isempty(strip(l))]
    push!(peds, (basename(ARGS[1]), ([r[2] for r in rows], [r[3] for r in rows])))
end
@printf("threads %d\n%-30s %8s %8s %8s %8s %8s\n", Threads.nthreads(), "pedigree", "N", "0.7.14", "hybrid", "Huang", "max|Δ|")
for (lab, (s, d)) in peds
    p = (sire = s, dam = d); N = length(s)
    Old._inbreeding_by_sire(s, d, N); nrm_diag(p); huang_mi(s, d)
    t0 = minimum(@elapsed(Old._inbreeding_by_sire(s, d, N)) for _ = 1:3)
    t1 = minimum(@elapsed(nrm_diag(p)) for _ = 1:3)
    t2 = minimum(@elapsed(huang_mi(s, d)) for _ = 1:3)
    K = nrm_diag(p)
    @printf("%-30s %8d %8.3f %8.3f %8.3f %8.1e\n", lab, N, t0, t1, t2, max(maximum(abs, K - Old._inbreeding_by_sire(s, d, N)), maximum(abs, K .- 1 - huang_mi(s, d)))); flush(stdout)
end
