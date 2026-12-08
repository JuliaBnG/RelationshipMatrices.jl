# Time nrm_diag (by sire, 0.7.14) against the Meuwissen-Luo heap version it
# replaced (0.7.13, kept as RelationshipMatrices._meuwissen_luo) and the
# original Meuwissen and Luo (1992), on simulated pedigrees; also ainv.
#   julia --project=bench -t 1 bench/inbreeding/benchmark.jl
#   julia --project=bench -t 8 bench/inbreeding/benchmark.jl
# One run per case after compilation; the 1992 algorithm only where it takes
# less than about a minute.
using RelationshipMatrices, Random, Printf
include(joinpath(@__DIR__, "ml1992.jl"))
const RM = RelationshipMatrices

cases = [
    #  label                                 ngen     ng back nsire  ml1992
    ("10 gen × 10k, 500 sires",                10, 10_000, 1,   500, true),
    ("20 gen × 5k, 50 sires",                  20,  5_000, 1,    50, true),
    ("100 gen × 300, 10 sires",               100,    300, 1,    10, true),
    ("200 gen × 100, 5 sires, overlap 2",     200,    100, 2,     5, true),
    ("10 gen × 5k, 2500 sires",                10,  5_000, 1, 2_500, true),
    ("20 gen × 5k, 2500 sires",                20,  5_000, 1, 2_500, false),
    ("30 gen × 2k, every male a sire",         30,  2_000, 1, 2_000, false),
    ("50 gen × 1k, every male, overlap 3",     50,  1_000, 3, 1_000, false),
    ("20 gen × 20k, 400 sires",                20, 20_000, 1,   400, false),
]
let (s, d) = pedigree(3, 50; rng = Xoshiro(1))
    p = (sire = s, dam = d); nrm_diag(p); ainv(p); RM._meuwissen_luo(s, d, length(s)); ml1992(s, d)
end
println("Threads: ", Threads.nthreads(), "  Julia ", VERSION, "  ", Sys.cpu_info()[1].model)
@printf("%-36s %8s %9s %9s %9s %9s %9s\n", "pedigree", "N", "ML1992", "heap", "nrm_diag", "ainv", "max|Δ|")
for (lab, ngen, ng, back, nsire, doml) in cases
    s, d = pedigree(ngen, ng; back, nsire, rng = Xoshiro(7))
    p = (sire = s, dam = d)
    t0 = doml ? @elapsed(ml1992(s, d)) : NaN
    t1 = @elapsed k1 = RM._meuwissen_luo(s, d, length(s))
    t2 = @elapsed k2 = nrm_diag(p)
    t3 = @elapsed ainv(p)
    @printf("%-36s %8d %9s %9.3f %9.3f %9.3f %9.1e\n", lab, length(s),
        doml ? @sprintf("%.3f", t0) : "—", t1, t2, t3, maximum(abs, k1 - k2))
    flush(stdout)
end
