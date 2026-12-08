# Time nrm(ped, ids) (A22, 0.7.15: pruned, blocked) against the 0.7.14 engine
# (kept as RelationshipMatrices._nrm_subset_colleau) on a pedigree file.
#   julia --project=bench -t T bench/nrm-subset.jl PEDFILE [n2=20000] [old]
# PEDFILE: `id sire dam`, ids 1:N in row order, parents first, 0 unknown.
using RelationshipMatrices, LinearAlgebra, Random, Printf
const RM = RelationshipMatrices
rows = [parse.(Int, split(l)) for l in eachline(ARGS[1]) if !isempty(strip(l))]
ped = (sire = [r[2] for r in rows], dam = [r[3] for r in rows]); N = length(rows)
n2 = length(ARGS) >= 2 && all(isdigit, ARGS[2]) ? parse(Int, ARGS[2]) : 20_000
doold = "old" in ARGS
nrm(ped, [N - 1, N]); RM._nrm_subset_colleau(ped, [N - 1, N], Float64)
println("Threads: ", Threads.nthreads(), "  N = $N  n2 = $n2  ", Sys.cpu_info()[1].model)
for (lab, ids) in (("youngest", collect(N-n2+1:N)), ("random", sort(randperm(Xoshiro(1), N)[1:n2])))
    GC.gc()
    st = @timed A = nrm(ped, ids)
    @printf("%-9s new %7.2f s  alloc %6.2f GB  symmetric %s", lab, st.time, st.bytes / 1e9, issymmetric(A))
    if doold
        GC.gc()
        so = @timed B = RM._nrm_subset_colleau(ped, ids, Float64)
        @printf("   old %7.2f s  alloc %6.1f GB   speed-up %5.1f×  max|Δ| %.1e", so.time, so.bytes / 1e9,
            so.time / st.time, maximum(abs, A - B))
        B = nothing
    end
    println(); flush(stdout)
    A = nothing
end
