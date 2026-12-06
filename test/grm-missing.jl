@testset "GRM with missing genotypes (mean imputation)" begin
    rng = Xoshiro(2026)
    nlc, nid = 300, 40
    p = 0.05 .+ 0.9 .* rand(rng, nlc)
    gt = Int8[(rand(rng) < p[l]) + (rand(rng) < p[l]) for l in 1:nlc, j in 1:nid]
    U = Union{Int8,Missing}
    gu = Matrix{U}(gt)
    methods = (:vanraden1, :vanraden2, :dominance)

    # no missing values: identical to the Int8 method, with every option
    for method in methods
        @test grm(gu; method) == grm(gt; method)
        @test grm(gu, p; method, maf = 0.1, loci = 1:2:nlc, delta = 0.02, T = Float32) ==
              grm(gt, p; method, maf = 0.1, loci = 1:2:nlc, delta = 0.02, T = Float32)
    end

    # with missing values: the explicit mean-imputed (centred-to-0) formula
    gm = copy(gu)
    for j in 1:nid, l in 1:nlc
        rand(rng) < (j <= 10 ? 0.3 : 0.02) && (gm[l, j] = missing)
    end
    gm[7, :] .= missing                        # a locus with no calls
    pm = RelationshipMatrices._allele_freq(gm)
    @test isnan(pm[7])
    for l in (1, 50, 300)
        c = collect(skipmissing(gm[l, :]))
        @test pm[l] ≈ sum(c) / 2length(c)
    end
    keep = [l for l in 1:nlc if 0 < pm[l] < 1]
    @test 7 ∉ keep
    q = pm[keep]
    function code(method, g, x)
        ismissing(g) && return 0.0
        method == :vanraden1 && return g - 2x
        method == :vanraden2 && return (g - 2x) / sqrt(2x * (1 - x))
        return (-2x^2, 2x * (1 - x), -2(1 - x)^2)[g+1]
    end
    scale = Dict(:vanraden1 => 2sum(q .* (1 .- q)), :vanraden2 => length(q),
        :dominance => sum((2 .* q .* (1 .- q)) .^ 2))
    for method in methods
        W = [code(method, gm[keep[k], j], q[k]) for k in eachindex(keep), j in 1:nid]
        G = grm(gm; method)
        @test size(G) == (nid, nid)            # no animal dropped
        @test G ≈ W'W ./ scale[method]
        @test minimum(eigvals(Symmetric(G))) > -1e-10   # PSD
    end
    # the dominance code of a missing genotype is its HWE expectation
    x = 0.3
    @test (1 - x)^2 * -2x^2 + 2x * (1 - x) * 2x * (1 - x) + x^2 * -2(1 - x)^2 ≈ 0 atol = 1e-15

    # call-rate filter: the same as the GRM on the loci that pass it, with the
    # frequencies of the full data
    cr = [count(!ismissing, view(gm, l, :)) / nid for l in 1:nlc]
    pass = findall(>=(0.95), cr)
    @test grm(gm; callrate = 0.95) ≈ grm(gm, pm; loci = pass)
    @test grm(gm; callrate = 0.95, maf = 0.2) ≈ grm(gm, pm; loci = pass, maf = 0.2)
    @test_throws ArgumentError grm(gm; callrate = 1.5)

    # dosages outside 0:2 are still rejected, in both element types
    bad = copy(gm)
    bad[3, 3] = Int8(9)
    @test_throws ArgumentError grm(bad)
    bad = copy(gt)
    bad[3, 3] = Int8(-1)
    @test_throws ArgumentError grm(bad)

    # animal filter: indices, never applied inside grm
    @test keep_animals(gm; callrate = 0.9) == collect(11:nid)
    @test keep_animals(gm; callrate = 0.0) == collect(1:nid)
    ka = keep_animals(gm; callrate = 0.9)
    @test grm(gm[:, ka], pm) ≈ grm(gm, pm)[ka, ka]
    @test_throws ArgumentError keep_animals(gm; callrate = -0.1)
end
