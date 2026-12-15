# Unknown parents with the mean inbreeding of the birth year (VanRaden 1992;
# Aguilar and Misztal 2008), against inbupgf90 1.49 (--yob --niter 20) and
# the tabular recursion.
@testset "VanRaden's unknown parents (yob)" begin
    # inbupgf90 --pedfile ped --yob --niter 20 --method 2 on this pedigree:
    # F = 0 for 1–8, 0.25 for 9–14, 0.28125 for 15
    ped = (sire = [0, 0, 0, 0, 1, 1, 3, 3, 5, 7, 0, 5, 11, 11, 13],
           dam  = [0, 0, 0, 0, 2, 2, 4, 4, 6, 8, 0, 0, 9, 10, 14])
    yob = [2001, 2001, 2001, 2001, 2002, 2002, 2002, 2002, 2003, 2003, 2003, 2003, 2004, 2004, 2005]
    v = vanraden_fbar(ped, yob)
    @test v.year == [2001, 2002, 2003, 2004, 2005]
    @test v.F ≈ [0, 0, 0, 0, 0, 0, 0, 0, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.28125] atol = 1e-12
    @test v.Fbar ≈ [0, 0, 0.25, 0.25, 0.28125] atol = 1e-12
    @test nrm_diag(ped; yob = yob) ≈ 1 .+ v.F
    @test nrm_diag(ped; yob = yob, m = 10) ≈ 1 .+ v.F[1:10]

    # simulated yearly cohorts with 25 % of parents unknown: the fixed point
    # and the tabular recursion (pedigree sorted by year)
    rng = Xoshiro(1992)
    nper, ny = 60, 7
    sire, dam, born = zeros(Int, nper), zeros(Int, nper), fill(1, nper)
    for y = 2:ny, _ = 1:nper
        pool = findall(b -> y - 3 ≤ b ≤ y - 1, born)
        push!(sire, rand(rng) < 0.25 ? 0 : rand(rng, filter(isodd, pool)[1:6]))
        push!(dam, rand(rng) < 0.25 ? 0 : rand(rng, filter(iseven, pool)[1:20]))
        push!(born, y)
    end
    ped = (sire = sire, dam = dam)
    N = length(sire)
    v = vanraden_fbar(ped, born)
    known = (sire .> 0) .& (dam .> 0)
    for (k, y) in enumerate(v.year)          # F̄ = mean over both-known animals
        m = known .& (born .== y)
        @test v.Fbar[k] ≈ (any(m) ? sum(v.F[m]) / count(m) : 0.0) atol = 1e-12
        @test all(v.F[.!known .& (born .== y)] .≈ v.Fbar[k])
    end
    c = 2 .* v.Fbar
    A = zeros(N, N)
    for i = 1:N
        s, d = sire[i], dam[i]
        u = c[born[i]]
        for j = 1:i-1
            A[i, j] = A[j, i] = 0.5 * ((s > 0 ? A[j, s] : u) + (d > 0 ? A[j, d] : u))
        end
        A[i, i] = 1 + 0.5 * (s > 0 && d > 0 ? A[s, d] : u)
    end
    @test nrm(ped; yob = born) ≈ A atol = 1e-12
    ids = sort(unique(rand(rng, 1:N, 50)))
    A22 = nrm(ped, ids; yob = born)
    @test A22 ≈ A[ids, ids] atol = 1e-12
    @test A22 == A22'
    @test nrm(ped, ids; yob = born, T = Float32) ≈ Float32.(A[ids, ids])
    @test nrm_diag(ped; yob = born) ≈ diag(A)
    # without unknown parents (beyond the founders' year) nothing changes
    ped0 = (sire = [0, 0, 1, 1, 3], dam = [0, 0, 2, 2, 4])
    @test nrm(ped0; yob = [1, 1, 2, 2, 3]) ≈ nrm(ped0)
    @test_throws DimensionMismatch vanraden_fbar(ped0, [1, 1, 2])
end
