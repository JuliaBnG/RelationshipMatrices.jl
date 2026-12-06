@testset "Γ̂ for metafounders (Garcia-Baccino et al. 2017)" begin
    # gene dropping at unlinked loci; founders of population g have parents -g;
    # returns sire, dam, genotypes (loci × animals) and generation
    function gdrop(rng, P; nf = 40, ngen = 4, nper = 60, cross_from = 0)
        npop, nl = size(P)
        s, d, gen, pop = Int[], Int[], Int[], Int[]
        H1, H2 = BitVector[], BitVector[]
        for g in 1:npop, _ in 1:nf
            push!(s, -g); push!(d, -g); push!(gen, 0); push!(pop, g)
            push!(H1, BitVector(rand(rng, nl) .< P[g, :])); push!(H2, BitVector(rand(rng, nl) .< P[g, :]))
        end
        gam(i) = ifelse.(rand(rng, Bool, nl), H1[i], H2[i])
        for t in 1:ngen
            prev = findall(==(t - 1), gen)
            for g in 1:npop, _ in 1:nper
                c = cross_from > 0 && t >= cross_from && rand(rng) < 0.5 ? prev : filter(i -> pop[i] == g, prev)
                a, b = rand(rng, c), rand(rng, c)
                push!(s, a); push!(d, b); push!(gen, t); push!(pop, g)
                push!(H1, gam(a)); push!(H2, gam(b))
            end
        end
        return s, d, Int8.(hcat(H1...) .+ hcat(H2...)), gen
    end
    betap(rng, n) = 0.01 .+ 0.98 .* rand(rng, n) .^ 1.8                    # skewed, mean ≈ 0.36

    @testset "input checks" begin
        ped = (sire = [-1, -1, 1], dam = [-1, -1, 2])
        gt = Int8[0 1 2; 1 1 0]
        @test_throws ArgumentError gamma_hat(ped, gt, 1:3; method = :mm)
        @test_throws DimensionMismatch gamma_hat(ped, gt, 1:2)
        @test_throws ArgumentError gamma_hat(ped, Int8[0 1 3; 1 1 0], 1:3)
        @test_throws ArgumentError gamma_hat((sire = [-1, 0, 1], dam = [-1, -1, 2]), gt, 1:3)
        @test_throws ArgumentError gamma_hat((sire = [-1, -2, 1], dam = [-1, -2, 2]), gt[:, 1:1], [1])
    end

    @testset "no pedigree: GLS (uncorrected) = naïve; all close to 8E[(p − ½)²]" begin
        rng = Xoshiro(1)
        nl = 2000
        p = betap(rng, nl)
        M = Int8.((rand(rng, nl, 200) .< p) .+ (rand(rng, nl, 200) .< p))
        ped = (sire = fill(-1, 200), dam = fill(-1, 200))
        @test gamma_hat(ped, M, 1:200; method = :gls, correct = false).Γ ≈ gamma_hat(ped, M, 1:200; method = :naive).Γ
        truth = 8 * sum(abs2, p .- 0.5) / nl
        for m in (:ml, :gls)
            @test abs(gamma_hat(ped, M, 1:200; method = m).Γ[1] - truth) < 0.02
        end
        # unknown parents 0 are one metafounder
        @test gamma_hat((sire = zeros(Int, 200), dam = zeros(Int, 200)), M, 1:200).Γ ≈ gamma_hat(ped, M, 1:200).Γ
    end

    @testset "EM reaches the maximum of the marginal likelihood" begin
        rng = Xoshiro(2)
        s, d, M, gen = gdrop(rng, reshape(0.2 .+ 0.6 .* rand(rng, 200), 1, :); nf = 15, ngen = 3, nper = 15)
        G = findall(>=(2), gen)
        n2 = length(G)
        A22 = nrm((sire = max.(s, 0), dam = max.(d, 0)))[G, G]
        Mt = Float64.(M[:, G])' .- 1
        σ² = 0.4
        AQ = RelationshipMatrices._a22inv_times(s, d, G, ones(n2, 1))
        @test AQ ≈ A22 \ ones(n2, 1)
        K = Symmetric(ones(1, n2) * AQ)
        B = RelationshipMatrices._gt_cross(AQ, M[:, G])
        @test B ≈ AQ' * Mt
        Σ0, _, _, conv = RelationshipMatrices._gamma_em(K, B, _ -> σ², 1e-12, 10_000)
        @test conv
        ll(v) = (F = cholesky(Symmetric(σ² * A22 + v * ones(n2, n2))); -(size(Mt, 2) * logdet(F) + sum(abs2, F.L \ Mt)) / 2)
        h = 1e-4
        @test abs(ll(Σ0[1] + h) - 2ll(Σ0[1]) + ll(Σ0[1] - h)) > 0          # curvature exists
        @test ll(Σ0[1]) >= max(ll(Σ0[1] + h), ll(Σ0[1] - h))
        @test abs(ll(Σ0[1] + h) - ll(Σ0[1] - h)) / 2h < 1e-3               # score ≈ 0
    end

    @testset "recovery: one population and two with crosses" begin
        rng = Xoshiro(3)
        nl = 3000
        p = betap(rng, nl)
        s, d, M, gen = gdrop(rng, reshape(p, 1, :); nf = 80, ngen = 5, nper = 150)
        G = findall(>=(3), gen)
        ped = (sire = s, dam = d)
        truth = 8 * sum(abs2, p .- 0.5) / nl
        ml = gamma_hat(ped, M[:, G], G)
        gls = gamma_hat(ped, M[:, G], G; method = :gls)
        @test ml.converged
        @test abs(ml.Γ[1] - truth) < 0.015
        @test abs(gls.Γ[1] - ml.Γ[1]) < 0.003
        @test gamma_hat(ped, M[:, G], G; method = :naive).Γ[1] > gls.Γ[1]   # naïve biased upwards
        @test size(ml.p) == (1, nl) && all(0 .<= ml.p .<= 1) && size(ml.Q) == (length(G), 1)

        pB = clamp.(p .+ 0.15 .* randn(rng, nl), 0.01, 0.99)
        P = permutedims(hcat(p, pB))
        s, d, M, gen = gdrop(rng, P; nf = 80, ngen = 5, nper = 120, cross_from = 3)
        G = findall(>=(3), gen)
        truth = 8 .* (P .- 0.5) * (P .- 0.5)' ./ nl
        r = gamma_hat((sire = s, dam = d), M[:, G], G)
        @test r.converged && issymmetric(r.Γ) && isposdef(r.Γ)
        @test maximum(abs, r.Γ - truth) < 0.02
        @test maximum(abs, gamma_hat((sire = s, dam = d), M[:, G], G; method = :gls).Γ - r.Γ) < 0.003
    end

    @testset "hinv_apy with metafounders" begin
        rng = Xoshiro(4)
        nl = 1500
        P = permutedims(hcat(betap(rng, nl), betap(rng, nl)))
        s, d, M, gen = gdrop(rng, P; nf = 20, ngen = 3, nper = 30, cross_from = 2)
        G = findall(>=(1), gen)
        ped = (sire = s, dam = d)
        gt = M[:, G]
        Γ = gamma_hat(ped, gt, G).Γ
        p5 = fill(0.5, nl)
        G05 = grm(gt, p5)
        n2 = length(G)
        N = length(s)
        for δ in (0.0, 0.05)
            full = hinv(ped, G05, G; metafounders = Γ, delta = δ)
            Ha = hinv_apy(ped, gt, p5, G, 1:n2; metafounders = Γ, delta = δ)
            @test size(Ha) == (N + 2, N + 2)
            @test maximum(abs, Ha - full) < 1e-8 * maximum(abs, full)
            core = sort(randperm(rng, n2)[1:60])
            Hc = hinv_apy(ped, gt, p5, G, core; metafounders = Γ, delta = δ)
            @test maximum(abs, Hc - hinv(ped, G05, G; metafounders = Γ, delta = δ, core = core)) < 1e-8 * maximum(abs, full)
            @test issymmetric(Hc)
        end
        @test_throws ArgumentError hinv_apy(ped, gt, p5, G, 1:n2; metafounders = Γ, tune = true)
        @test_throws DimensionMismatch hinv_apy(ped, gt, p5, G, 1:n2; metafounders = Γ[1:1, 1:1])
    end
end
