# Packed `grm(H; loci)` compaction: identical results to uncompacted subsetting.

@testset "Packed grm(H; loci) compaction" begin
    rng = MersenneTwister(20261129)
    nlc, nid = 2_000, 40
    B = BitMatrix(rand(rng, Bool, nlc, 2nid))
    # Force a few monomorphic loci so filtering is exercised
    B[5, :] .= false
    B[17, :] .= true
    H = BnGStructs.Haplotype(B)
    p_full = vec(mean(B; dims = 2))
    p_given = clamp.(p_full .+ 0.02 .* randn(rng, nlc), 0.01, 0.99)
    p_given[5] = 0.0
    p_given[17] = 1.0

    # Non-multiple-of-64 panel, unsorted with duplicates, spanning sparse words
    panel = [5, 17, 1300, 64, 65, 1, 1999, 64, 500, 501, 777, 128, 129, 300]
    panel_u = sort(unique(panel))
    H_sub = BnGStructs.Haplotype(B[panel_u, :])
    p_sub_given = p_given[panel_u]

    # Sample frequencies (p = nothing), with and without maf and delta
    @test grm(H; loci = panel) == grm(H_sub)
    @test grm(H; loci = panel, maf = 0.1) == grm(H_sub; maf = 0.1)
    @test grm(H; loci = panel, maf = 0.1, delta = 0.05) == grm(H_sub; maf = 0.1, delta = 0.05)
    @test grm(H; loci = panel, T = Float32) == grm(H_sub; T = Float32)

    # Supplied frequencies p
    @test grm(H, p_given; loci = panel) == grm(H_sub, p_sub_given)
    @test grm(H, p_given; loci = panel, maf = 0.15) == grm(H_sub, p_sub_given; maf = 0.15)

    # LocusSet method
    ls = BnGStructs.LocusSet("chip", Int32.(panel_u))
    @test grm(H, ls) == grm(H_sub)

    # Exact multiple-of-64 panel (64 and 128 loci)
    p64 = sort(randperm(rng, nlc)[1:64])
    p128 = sort(randperm(rng, nlc)[1:128])
    @test grm(H; loci = p64) == grm(BnGStructs.Haplotype(B[p64, :]))
    @test grm(H; loci = p128) == grm(BnGStructs.Haplotype(B[p128, :]))

    # Error cases
    @test_throws ArgumentError grm(H; loci = [0, 1])
    @test_throws ArgumentError grm(H; loci = [1, nlc + 1])
    @test_throws ErrorException grm(H; loci = Int[])
    @test_throws ErrorException grm(H; loci = [5, 17])
end
