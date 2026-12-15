# FGla (Meuwissen, Yu and Berg 2025). The new code was checked against
# Meuwissen's FGla.jl on its example: identical indicators, and with the same
# seed Gla and F to Float32 rounding. Here: a simulated pedigree with true
# segregation.
@testset "FGla" begin
    rng = Xoshiro(2025)
    # 4 generations: 8 founders, then 3 × 40, parents from the previous one
    gens = [1:8]
    sire, dam = zeros(Int, 8), zeros(Int, 8)
    for g = 1:3
        prev = gens[end]
        ms, fs = filter(isodd, prev), filter(iseven, prev)
        for _ = 1:40
            push!(sire, rand(rng, ms)); push!(dam, rand(rng, fs))
        end
        push!(gens, length(sire)-39:length(sire))
    end
    N = length(sire)
    ped = (sire = sire, dam = dam)
    nsnp, r = 800, 0.002
    pos = collect(range(1e6, step = r * 1e8, length = nsnp))
    hap = zeros(Int8, nsnp, 2N)                 # alleles 1, 2
    lab = zeros(UInt32, nsnp, 2N)               # founder-gamete labels
    Strue = zeros(Int8, nsnp, 2N)
    for i = 1:N, (h, p) in ((2i - 1, sire[i]), (2i, dam[i]))
        if p == 0
            hap[:, h] = rand(rng, Int8(1):Int8(2), nsnp)
            lab[:, h] .= h
            continue
        end
        st = rand(rng, 1:2)
        for j = 1:nsnp
            j > 1 && rand(rng) < r && (st = 3 - st)
            Strue[j, h] = st
            hap[j, h] = hap[j, 2p-2+st]
            lab[j, h] = lab[j, 2p-2+st]
        end
    end
    gt = Int8.([hap[j, 2i-1] + hap[j, 2i] - 2 for j = 1:nsnp, i = 1:N])
    S = segregation_indicators(ped, gt, 1:N, pos)
    @test size(S) == (nsnp, 2N) && eltype(S) == Int8
    @test all(iszero, S[:, 1:16])               # founders have no parents
    @test all(iszero, S[:, 17:96])              # nor phased parents (founders are not phased)
    g2 = 2first(gens[3])-1:2N                   # grandparents genotyped
    known = S[:, g2] .!= 0
    @test count(known) > 0.9length(known)
    @test count(S[:, g2][known] .== Strue[:, g2][known]) > 0.99count(known)

    # with the true indicators, founder alleles are the true labels and Gla is
    # the true IBD matrix
    ids = collect(gens[4])
    L = founder_alleles(ped, Strue, ids; rng)
    tl = lab[:, vec([2a - b for b = (1, 0), a in ids])]
    @test all(1:nsnp) do j        # same partition of gametes into founder alleles
        Dict(zip(L[j, :], tl[j, :])) |> d -> length(d) == length(unique(L[j, :])) == length(unique(tl[j, :]))
    end
    @test irm(L) ≈ irm(tl)
    # the output follows ids, the draws do not depend on their order
    p = reverse(eachindex(ids))
    L1 = founder_alleles(ped, S, ids; rng = Xoshiro(1))
    L2 = founder_alleles(ped, S, ids[p]; rng = Xoshiro(1))
    @test L2 == L1[:, vec([2k - b for b = (1, 0), k in p])]
    # without indicators, Gla averages to A
    S0 = zeros(Int8, 4000, 2N)
    G0 = irm(founder_alleles(ped, S0, ids; rng))
    @test maximum(abs, G0 .- nrm(ped, ids)) < 0.12
    @test sum(G0) / length(G0) ≈ sum(nrm(ped, ids)) / length(G0) atol = 0.01

    G = fgla(ped, gt, 1:N, pos; ids, rng = Xoshiro(3))
    @test G == irm(founder_alleles(ped, S, ids; rng = Xoshiro(3)))
    @test fgla(ped, gt, 1:N, pos; ids, rng = Xoshiro(3), T = Float32) ≈ Float32.(G)
    @test maximum(abs, G .- irm(tl)) < maximum(abs, G0 .- irm(tl))   # closer to the truth

    # long chromosomes do not underflow: 20,000 informative SNPs
    s = fill(Int8(1), 20_000); s[[5000, 12000]] .= 2
    RM = RelationshipMatrices
    @test RM._fgla_viterbi!(copy(s), 1e-4, 0.05, similar(s), similar(s)) == fill(1, 20_000)
    s[15001:end] .= 2
    v = RM._fgla_viterbi!(copy(s), 1e-4, 0.05, similar(s), similar(s))
    @test v[1:15000] == fill(1, 15000) && v[15001:end] == fill(2, 5000)

    @test_throws ArgumentError segregation_indicators(ped, fill(Int8(3), nsnp, N), 1:N, pos)
    @test_throws DimensionMismatch segregation_indicators(ped, gt, 1:N-1, pos)
    @test_throws ArgumentError segregation_indicators(ped, gt, [1:N-1; 1], pos)
    @test_throws DimensionMismatch founder_alleles(ped, S[:, 1:end-2], ids)
end
