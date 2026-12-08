# Inbreeding algorithms on a real pedigree file (not in the repository).
#   julia --project=bench -t T bench/inbreeding/realped.jl PEDFILE [ml1992]
# PEDFILE: whitespace-separated `id sire dam`, ids 1:N in row order, parents
# before offspring, 0 unknown. Prints the structure of the pedigree, then
# times the original Meuwissen-Luo (1992; only with `ml1992`), the 0.7.13
# heap engine, nrm_diag (0.7.14) and ainv, and checks them against each other
# and against diag(A22) of random subsets by Colleau's method (nrm(ped, ids)).
using RelationshipMatrices, Random, Printf, Statistics
include(joinpath(@__DIR__, "ml1992.jl"))
const RM = RelationshipMatrices

path = ARGS[1]
doml = "ml1992" in ARGS
rows = [parse.(Int, split(l)) for l in eachline(path) if !isempty(strip(l))]
id = first.(rows); sire = [r[2] for r in rows]; dam = [r[3] for r in rows]
id == 1:length(id) || error("ids must be 1:N in row order")
ped = (sire = sire, dam = dam)
validate_pedigree(ped)
N = length(sire)

# structure
depth = zeros(Int, N)
for i = 1:N
    s, d = sire[i], dam[i]
    depth[i] = 1 + max(s > 0 ? depth[s] : 0, d > 0 ? depth[d] : 0)
end
both = (sire .> 0) .& (dam .> 0)
noff_s = Dict{Int,Int}(); mates = Dict{Int,Set{Int}}()
for i in findall(both)
    noff_s[sire[i]] = get(noff_s, sire[i], 0) + 1
    push!(get!(mates, sire[i], Set{Int}()), dam[i])
end
nfam = length(unique(zip(sire[both], dam[both])))
offs = sort(collect(values(noff_s)); rev = true)
nm = [length(v) for v in values(mates)]
println("Threads: ", Threads.nthreads(), "  Julia ", VERSION, "  ", Sys.cpu_info()[1].model)
@printf("N %d; founders %d; one parent unknown %d; both parents known %d\n",
    N, count(i -> sire[i] == 0 && dam[i] == 0, 1:N), count(i -> (sire[i] == 0) != (dam[i] == 0), 1:N), count(both))
@printf("sires %d, dams %d, full-sib families %d (mean size %.2f)\n",
    length(unique(sire[sire .> 0])), length(unique(dam[dam .> 0])), nfam, count(both) / nfam)
@printf("offspring per sire (both parents known): median %d, max %d; top 10 sires %.1f%% of offspring\n",
    median(offs), offs[1], 100 * sum(offs[1:min(10, end)]) / sum(offs))
@printf("distinct mates per sire: median %d, max %d\n", median(nm), maximum(nm))
@printf("pedigree depth: max %d, mean %.1f; animals per depth: %s\n", maximum(depth), mean(depth),
    join([count(==(g), depth) for g = 1:min(maximum(depth), 12)], " ") * (maximum(depth) > 12 ? " …" : ""))
flush(stdout)

# compile on a small prefix
let p = (sire = sire[1:2000], dam = dam[1:2000])
    nrm_diag(p); ainv(p); RM._meuwissen_luo(p.sire, p.dam, 2000); ml1992(p.sire, p.dam)
end

println("\n== Time (s) ==")
t0 = doml ? @elapsed(k0 = ml1992(sire, dam)) : NaN
t1 = @elapsed k1 = RM._meuwissen_luo(sire, dam, N)
t2 = @elapsed k2 = nrm_diag(ped)
t3 = @elapsed ainv(ped)
@printf("ML1992 %s  heap (0.7.13) %.3f  nrm_diag (0.7.14) %.3f  ainv %.3f\n",
    doml ? @sprintf("%.3f", t0) : "—", t1, t2, t3)
@printf("max|nrm_diag - heap| %.1e%s\n", maximum(abs, k2 - k1),
    doml ? @sprintf("  max|nrm_diag - ML1992| %.1e", maximum(abs, k2 - k0)) : "")
F = k2 .- 1
@printf("F: mean %.4f, max %.4f, inbred animals %d (%.1f%%)\n", mean(F), maximum(F), count(>(0), F), 100 * count(>(0), F) / N)

# independent check: diag(A22) of random subsets by Colleau's indirect method
rng = Xoshiro(1)
for (lab, pool) in (("youngest 20 000", max(1, N - 19_999):N), ("all", 1:N))
    ids = sort(rand(rng, pool, 1_500) |> unique)
    A22 = nrm(ped, ids)
    @printf("diag(A22) of %d random animals (%s): max|Δ| %.1e\n", length(ids), lab,
        maximum(abs, [A22[k, k] for k in eachindex(ids)] - k2[ids]))
end
