@testset "G core rows: exact Float32 product equals Float64 and grm" begin
    RM = RelationshipMatrices
    rng = Xoshiro(20261226)
    for (nlc, n2, nc, blk, panel) in ((500, 300, 120, 64, 50), (300, 211, 211, 4096, 4096),
                                      (37, 9, 4, 5, 4))
        gt = Int8.(rand(rng, 0:2, nlc, n2))
        gt[1, :] .= 0                                          # a monomorphic locus
        p = clamp.(vec(sum(gt; dims = 2)) ./ 2n2 .+ 0.05 .* randn(rng, nlc), 0.01, 0.99)
        p[1] = 0.0
        core = sort(randperm(rng, n2)[1:nc])
        loci = RM._grm_loci(p, 0.0, nothing)
        a = RM._grm_core_rows(gt, p, core, :vanraden1, loci; exact32 = false, blk)
        b = RM._grm_core_rows(gt, p, core, :vanraden1, loci; blk, panel)
        G = Matrix(grm(gt, p))
        @test b[1] ≈ a[1] atol = 1e-12
        @test b[1] ≈ G[core, :] atol = 1e-12
        @test b[2] ≈ a[2] atol = 1e-12
        @test b[2] ≈ diag(G) atol = 1e-12
        @test b[3] ≈ a[3] rtol = 1e-12
        @test b[1] isa Matrix{Float64}
        # VanRaden 2 keeps the Float64 path
        c = RM._grm_core_rows(gt, p, core, :vanraden2, loci; blk)
        @test c[1] ≈ Matrix(grm(gt, p; method = :vanraden2))[core, :] atol = 1e-12
    end
end
