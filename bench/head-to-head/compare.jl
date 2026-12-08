# Agreement of the head-to-head outputs with RelationshipMatrices.
#   julia --project=bench bench/head-to-head/compare.jl PEDFILE OUTDIR N2
using Printf
ped, out, n2 = ARGS[1], ARGS[2], parse(Int, ARGS[3])
N = count(!isempty ∘ strip, eachline(ped))
function readF(f; header = false)
    v = fill(NaN, N)
    for (k, l) in enumerate(eachline(f))
        (header && k == 1) && continue
        a = split(l); v[parse(Int, a[1])] = parse(Float64, a[2])
    end
    return v
end
F = readF(joinpath(out, "rm_F.txt"))
A = reshape(reinterpret(Float64, read(joinpath(out, "rm_A22.bin"))), n2, n2)
rep(lab, f) = isfile(f) ? (v = readF(f; header = endswith(f, ".txt") && !endswith(f, "solinb"));
    @printf("%-28s F: missing %d, max|Δ| %.1e\n", lab, count(isnan, v), maximum(abs, filter(!isnan, v - F)))) :
    println(lab, ": no output")
rep("inbupgf90 --method 3", joinpath(out, "inb3/ped.solinb"))
rep("inbupgf90 --method 2", joinpath(out, "inb2/ped.solinb"))
rep("visPedigree", joinpath(out, "r/vis_F.txt"))
rep("nadiv", joinpath(out, "r/nadiv_F.txt"))
f = joinpath(out, "r/vis_A22.bin")
isfile(f) ? @printf("%-28s A22: max|Δ| %.1e\n", "visPedigree", maximum(abs, reshape(reinterpret(Float64, read(f)), n2, n2) - A)) :
    println("visPedigree A22: no output")
f = joinpath(out, "inbl/list.nrmcoeff"); id0 = N - n2
let
if isfile(f) && filesize(f) > 0
    local mx = 0.0; local n = 0
    for l in eachline(f)
        a = split(l); i, j = parse(Int, a[1]) - id0, parse(Int, a[2]) - id0
        mx = max(mx, abs(A[i, j] - parse(Float64, a[3]))); n += 1
    end
    @printf("%-28s A22: %d of %d pairs, max|Δ| %.1e (3-decimal output)\n", "inbupgf90 nrmcoeff", n, n2^2, mx)
else
    println("inbupgf90 nrmcoeff: no output")
end
end
