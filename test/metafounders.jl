@testset "Metafounders (Legarra et al. 2015)" begin
    rng = Xoshiro(2015)
    # random pedigree: base animals from ng metafounders, then 4 generations
    function mf_ped(rng, ng; nbase = 6, ngen = 4, nper = 8)
        s, d = Int[], Int[]
        for _ in 1:nbase
            push!(s, -rand(rng, 1:ng)); push!(d, -rand(rng, 1:ng))
        end
        for _ in 1:ngen
            n = length(s)
            for _ in 1:nper
                r = rand(rng)
                # mostly known parents, some from a metafounder, a few unknown (0)
                p1 = r < 0.8 ? rand(rng, 1:n) : (r < 0.95 ? -rand(rng, 1:ng) : 0)
                p2 = rand(rng) < 0.85 ? rand(rng, 1:n) : -rand(rng, 1:ng)
                push!(s, p1); push!(d, p2)
            end
        end
        return DataFrame(sire = s, dam = d)
    end
    function rand_gamma(rng, ng)
        X = randn(rng, ng, ng)
        Γ = 0.05 .* (X * X') ./ ng .+ Diagonal(0.3 .+ 0.4 .* rand(rng, ng))
        return Matrix((Γ + Γ') / 2)
    end

    for ng in (1, 2, 3), _ in 1:5
        ped = mf_ped(rng, ng)
        Γ = rand_gamma(rng, ng)
        N = nrow(ped)
        A = nrm_mf(ped, Γ)
        Ai = ainv_mf(ped, Γ)
        @test size(Ai) == (N + ng, N + ng) && issymmetric(Ai)
        @test Matrix(Ai) * A ≈ I(N + ng) atol = 1e-10
        @test A[N+1:end, N+1:end] == Γ
        K, D = RelationshipMatrices._mf_diag(Vector(ped.sire), Vector(ped.dam), Γ)
        @test K ≈ diag(A)[1:N]
        @test all(>(0), D)
    end

    # base animals: a founder from metafounder g has self-relationship
    # 1 + γ_gg/2, and two founders of bases g and h are related by γ_gh
    Γ = [0.6 0.2; 0.2 0.4]
    ped = DataFrame(sire = [-1, -1, -2, 1], dam = [-1, -1, -2, 3])
    A = nrm_mf(ped, Γ)
    @test A[1, 1] ≈ 1 + 0.3 && A[3, 3] ≈ 1 + 0.2
    @test A[1, 2] ≈ 0.6 && A[1, 3] ≈ 0.2
    @test A[4, 4] ≈ 1 + 0.5 * A[1, 3]
    # γ → 0 recovers the ordinary A among the animals
    ped0 = DataFrame(sire = [-1, -1, 1, 1], dam = [-1, -1, 2, 3])
    @test nrm_mf(ped0, fill(1e-12, 1, 1))[1:4, 1:4] ≈ Matrix(nrm(DataFrame(sire = [0, 0, 1, 1], dam = [0, 0, 2, 3]))) atol = 1e-10

    # argument checks
    @test_throws DimensionMismatch ainv_mf(ped, [0.5;;])
    @test_throws ArgumentError ainv_mf(ped, [0.5 0.6; 0.6 0.5])        # not PD
    @test_throws ArgumentError ainv_mf(ped, [0.5 0.1; 0.2 0.5])        # not symmetric
    @test_throws ArgumentError ainv_mf(DataFrame(sire = [0, 2], dam = [0, 0]), [0.5;;])

    # H⁻¹ with metafounders: the explicit form, and inv(H⁻¹) has G as its genotyped block
    ped = mf_ped(rng, 2; nbase = 8, ngen = 4, nper = 10)
    Γ = rand_gamma(rng, 2)
    N = nrow(ped)
    ids = sort(randperm(rng, N)[1:12])
    nlc = 400
    gt = Int8.(rand(rng, 0:2, nlc, length(ids)))
    G05 = grm(gt, fill(0.5, nlc))
    for delta in (0.05, 0.2)
        Hi = hinv(ped, G05, ids; metafounders = Γ, delta)
        A = nrm_mf(ped, Γ)
        A22 = A[ids, ids]
        Gs = (1 - delta) .* G05 .+ delta .* A22
        Hx = inv(A)
        Hx[ids, ids] .+= inv(Gs) .- inv(A22)
        @test size(Hi) == (N + 2, N + 2) && issymmetric(Hi)
        @test Matrix(Hi) ≈ Hx rtol = 1e-8
        H = inv(Matrix(Hi))
        @test H[ids, ids] ≈ Gs rtol = 1e-8
        # closed form (Legarra et al. 2009): H = A + A₍·₂₎A₂₂⁻¹(G* − A₂₂)A₂₂⁻¹A₍₂·₎,
        # metafounders included (they are ancestors of the genotyped animals)
        B = A[:, ids] / A22
        @test H ≈ A .+ B * (Gs .- A22) * B' rtol = 1e-8
    end
    @test RelationshipMatrices._nrm_mf_subset(ainv_mf(ped, Γ), ids, Float64) ≈ nrm_mf(ped, Γ)[ids, ids]
    @test_throws ArgumentError hinv(ped, G05, ids; metafounders = Γ, delta = 0.05, tune = true)
    @test_throws ArgumentError hinv(ped, G05, [ids[1:end-1]; N + 1]; metafounders = Γ, delta = 0.05)
end
