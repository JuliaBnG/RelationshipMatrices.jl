# Verify RelationshipMatrices' Meuwissen–Luo inbreeding (heap version) and
# ainv against a dense reference, and time it against the original 1992
# algorithm (ordered linked list of ancestors, consecutive full sibs only).
using RelationshipMatrices, LinearAlgebra, SparseArrays, Random, Printf, Statistics

include(joinpath(@__DIR__, "ml1992.jl"))

# The Meuwissen-Luo heap engine of nrm_diag up to 0.7.13 (kept in the package).
heap_ml(p) = RelationshipMatrices._meuwissen_luo(p.sire, p.dam, length(p.sire))

ped(s, d) = (sire = s, dam = d)

# ---------------------------------------------------------------------------
println("Threads: ", Threads.nthreads(), "  Julia ", VERSION); flush(stdout)

println("\n== Correctness against dense A (nrm) ==")
for (ngen, ng, back, nsire) in [(30, 100, 1, 5), (60, 50, 3, 2), (10, 300, 2, 15)]
    s, d = pedigree(ngen, ng; back, nsire, rng = Xoshiro(ngen))
    p = ped(s, d)
    A = nrm(p)
    k_rm = heap_ml(p)
    k_ml = ml1992(s, d)
    Ai = ainv(p)
    @printf("N=%5d  maxF=%.3f  |diag-RM|=%.1e  |diag-ML92|=%.1e  |Ainv-inv(A)|=%.1e  |Ainv*A-I|=%.1e\n",
        length(s), maximum(k_rm) - 1, maximum(abs, diag(A) - k_rm), maximum(abs, diag(A) - k_ml),
        maximum(abs, Matrix(Ai) - inv(A)), maximum(abs, Ai * A - I)); flush(stdout)
end

println("\n== Timing: RM heap version against the original 1992 algorithm ==")
@printf("%-34s %9s %7s %10s %10s %7s %9s\n", "pedigree", "N", "meanF", "ML1992 s", "RM s", "ratio", "max|Δ|"); flush(stdout)
for (lab, ngen, ng, back, nsire) in [
        ("shallow 10 gen × 10k, 500 sires", 10, 10_000, 1, 500),
        ("20 gen × 5k, 50 sires", 20, 5_000, 1, 50),
        ("deep 100 gen × 300, 10 sires", 100, 300, 1, 10),
        ("deep 200 gen × 100, 5 sires, overlap 2", 200, 100, 2, 5),
        ("20 gen × 20k, 400 sires", 20, 20_000, 1, 400),
    ]
    s, d = pedigree(ngen, ng; back, nsire, rng = Xoshiro(7))
    p = ped(s, d)
    ml1992(s[1:100], d[1:100]); heap_ml(ped(s[1:100], d[1:100]))   # compile
    println(stderr, "start ", lab, " N=", length(s), " ", time()); flush(stderr)
    t1 = @elapsed k1 = ml1992(s, d)
    t2 = @elapsed k2 = heap_ml(p)
    t3 = @elapsed ainv(p)
    @printf("%-34s %9d %7.4f %10.3f %10.3f %7.1f %9.1e   (ainv %.3f s)\n", lab, length(s),
        mean(k2) - 1, t1, t2, t1 / t2, maximum(abs, k1 - k2), t3); flush(stdout)
end
