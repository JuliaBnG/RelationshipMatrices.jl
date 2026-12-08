# RelationshipMatrices: F, A-inverse and A22 of the youngest n2 animals.
#   julia --project=bench -t T rm.jl PEDFILE N2   (writes rm_F.txt, rm_A22.bin once)
using RelationshipMatrices, Printf
rows = [parse.(Int, split(l)) for l in eachline(ARGS[1]) if !isempty(strip(l))]
ped = (sire = [r[2] for r in rows], dam = [r[3] for r in rows]); N = length(rows)
n2 = parse(Int, ARGS[2]); ids = collect(N-n2+1:N)
nrm_diag(ped); ainv(ped); nrm(ped, ids[1:2])          # compile
t(f) = (GC.gc(); s = @timed(f()); (s.value, s.time, s.bytes / 1e9))
K, tf, af = t(() -> nrm_diag(ped))
_, ta, aa = t(() -> ainv(ped))
A22, t2, a2 = t(() -> nrm(ped, ids))
@printf("threads %d: nrm_diag %.2f s (%.2f GB), ainv %.2f s (%.2f GB), A22 %d %.2f s (%.2f GB)\n",
    Threads.nthreads(), tf, af, ta, aa, n2, t2, a2)
if !isfile("rm_F.txt")
    open("rm_F.txt", "w") do io; foreach(i -> println(io, i, " ", K[i] - 1), 1:N); end
    write("rm_A22.bin", A22)
end
