using RelationshipMatrices, Random, Printf
include(joinpath(@__DIR__, "ml1992.jl"))

# The Meuwissen-Luo heap engine of nrm_diag up to 0.7.13 (kept in the package).
heap_ml(p) = RelationshipMatrices._meuwissen_luo(p.sire, p.dam, length(p.sire))
using Statistics
s, d = pedigree(20, 20_000; back = 1, nsire = 400, rng = Xoshiro(7))
p = (sire = s, dam = d)
heap_ml((sire = s[1:100], dam = d[1:100])); ml1992(s[1:100], d[1:100])
t = @elapsed k = heap_ml(p)
ta = @elapsed ainv(p)
println("N=$(length(s)) meanF=$(round(mean(k)-1, digits=4)) heap $(round(t, digits=2)) s, ainv $(round(ta, digits=2)) s"); flush(stdout)
# growth of both with pedigree depth: the first g generations of the same pedigree
for g in (2, 4, 6, 8)
    n = 20_000 * (g + 1)
    t1 = @elapsed k1 = ml1992(s[1:n], d[1:n])
    t2 = @elapsed k2 = heap_ml((sire = s[1:n], dam = d[1:n]))
    println("first $g gen (N=$n): ML1992 $(round(t1, digits=2)) s, RM $(round(t2, digits=2)) s, ratio $(round(t1/t2, digits=1)), max|Δ| $(maximum(abs, k1 - k2))"); flush(stdout)
end
