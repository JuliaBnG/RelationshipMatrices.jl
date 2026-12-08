# Compare the inbreeding algorithms of methods.jl: equality with the dense A
# and with nrm_diag, then time on simulated pedigrees.
#   julia --project=bench -t 8 bench/inbreeding/compare.jl [quick]
using RelationshipMatrices, LinearAlgebra, Random, Printf, Statistics
include(joinpath(@__DIR__, "methods.jl"))

quick = "quick" in ARGS
ped(s, d) = (sire = s, dam = d)
println("Threads: ", Threads.nthreads(), "  Julia ", VERSION); flush(stdout)

println("\n== Equality with the dense A ==")
for (ngen, ng, back, nsire) in [(30, 100, 1, 5), (60, 50, 3, 2), (10, 300, 2, 15), (20, 200, 2, 100)]
    s, d = pedigree(ngen, ng; back, nsire, rng = Xoshiro(ngen + nsire))
    a = diag(nrm(ped(s, d)))
    errs = [maximum(abs, f(s, d) - a) for f in (nrm_diag ∘ ped, colleau, hybrid, hybrid_t)]
    @printf("N=%5d  maxF=%.3f  |Δ| nrm_diag %.1e  colleau %.1e  hybrid %.1e  hybrid_t %.1e\n",
        length(s), maximum(a) - 1, errs...); flush(stdout)
end

cases = [
    ("10 gen × 10k, 500 sires", 10, 10_000, 1, 500),
    ("20 gen × 5k, 50 sires", 20, 5_000, 1, 50),
    ("deep 100 gen × 300, 10 sires", 100, 300, 1, 10),
    ("deep 200 gen × 100, 5 sires, ovl 2", 200, 100, 2, 5),
    ("20 gen × 2k, 1000 sires (2 mates)", 20, 2_000, 1, 1_000),
    ("20 gen × 20k, 400 sires", 20, 20_000, 1, 400),
]
quick && (cases = cases[1:3])

let (s, d) = pedigree(3, 50; rng = Xoshiro(1))   # compile
    heap_ml(ped(s, d)); colleau(s, d); hybrid(s, d); hybrid_t(s, d)
end
println("\n== Time (s) ==")
@printf("%-36s %8s %9s %9s %9s %9s %9s\n", "pedigree", "N", "heap_ml", "colleau", "hybrid", "hybrid_t", "max|Δ|")
flush(stdout)
for (lab, ngen, ng, back, nsire) in cases
    s, d = pedigree(ngen, ng; back, nsire, rng = Xoshiro(7))
    t0 = @elapsed k0 = heap_ml(ped(s, d))
    t1 = @elapsed k1 = colleau(s, d)
    t2 = @elapsed k2 = hybrid(s, d)
    t3 = @elapsed k3 = hybrid_t(s, d)
    δ = maximum(maximum(abs, k - k0) for k in (k1, k2, k3))
    @printf("%-36s %8d %9.3f %9.3f %9.3f %9.3f %9.1e\n", lab, length(s), t0, t1, t2, t3, δ)
    flush(stdout)
end
