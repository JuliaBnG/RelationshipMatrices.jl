@testset "HinvAPYOperator: matrix-free H⁻¹ equals hinv_apy" begin
    rng = Xoshiro(20261206)
    N = 400
    # gene drop through a random pedigree; `mf` codes base parents as metafounders 1 or 2
    function sim(rng, N, nlc; nbase = 40, mf = false)
        sire = [i <= nbase ? 0 : rand(rng, 1:i-1) for i = 1:N]
        dam = [i <= nbase ? 0 : rand(rng, 1:i-1) for i = 1:N]
        p = rand(rng, nlc) .* 0.8 .+ 0.1
        hap = falses(nlc, 2N)
        for i = 1:N, h = 1:2
            par = h == 1 ? sire[i] : dam[i]
            hap[:, 2i-2+h] = par == 0 ? rand(rng, nlc) .< p :
                             ifelse.(rand(rng, Bool, nlc), hap[:, 2par-1], hap[:, 2par])
        end
        if mf
            g = [i <= nbase ? 1 + (i > nbase ÷ 2) : 0 for i = 1:N]
            sire = [s == 0 ? -g[i] : s for (i, s) in enumerate(sire)]
            dam = [d == 0 ? -g[i] : d for (i, d) in enumerate(dam)]
        end
        return DataFrame(sire = sire, dam = dam), p, Int8.(hap[:, 1:2:end] .+ hap[:, 2:2:end])
    end
    ped, p, dosage = sim(rng, N, 500)
    gen = sort(randperm(rng, N)[1:180])
    gt = dosage[:, gen]
    n2 = length(gen)
    core = randperm(rng, n2)[1:70]
    for (method, delta, tau, omega, tune, cr) in ((:vanraden1, 0.05, 1.0, 1.0, false, core),
        (:vanraden1, 0.1, 1.3, 0.6, true, core), (:vanraden2, 0.05, 1.0, 1.0, true, core),
        (:vanraden1, 0.0, 1.0, 1.0, false, core), (:vanraden1, 0.05, 1.0, 1.0, false, 1:n2))
        Ha = hinv_apy(ped, gt, p, gen, cr; method, delta, tau, omega, tune)
        op = hinv_apy_operator(ped, gt, p, gen, cr; method, delta, tau, omega, tune, diag = :exact)
        @test size(op) == size(Ha) && eltype(op) == Float64
        x = randn(rng, N)
        X = randn(rng, N, 3)
        sc = maximum(abs, Ha)
        @test maximum(abs, op * x - Ha * x) < 1e-10 * sc * maximum(abs, x)
        @test maximum(abs, op * X - Ha * X) < 1e-10 * sc * maximum(abs, X)
        y = fill(NaN, N)
        @test mul!(y, op, x) ≈ Ha * x                      # y is overwritten
        @test diag(op) ≈ diag(Ha) atol = 1e-10 * sc
        # approximate diagonal: exact off the genotyped rows
        da = diag(hinv_apy_operator(ped, gt, p, gen, cr; method, delta, tau, omega, tune))   # default :approx
        ng = setdiff(1:N, gen)
        @test da[ng] ≈ diag(Ha)[ng]
    end
    # metafounders: N + n_g rows
    ped2, p2, dosage2 = sim(rng, N, 500; mf = true)
    gt2 = dosage2[:, gen]
    p5 = fill(0.5, 500)
    Γ = [0.5 0.3; 0.3 0.6]
    for (delta, cr) in ((0.0, core), (0.05, core), (0.05, 1:n2))
        Ha = hinv_apy(ped2, gt2, p5, gen, cr; delta, metafounders = Γ)
        op = hinv_apy_operator(ped2, gt2, p5, gen, cr; delta, metafounders = Γ, diag = :exact)
        @test size(op) == (N + 2, N + 2)
        X = randn(rng, N + 2, 2)
        @test maximum(abs, op * X - Ha * X) < 1e-10 * maximum(abs, Ha) * maximum(abs, X)
        @test diag(op) ≈ diag(Ha) atol = 1e-10 * maximum(abs, Ha)
    end
    # every animal genotyped: no A¹¹ block
    gall = collect(1:N)
    gtall = dosage
    Ha = hinv_apy(ped, gtall, p, gall, 1:150; delta = 0.05)
    op = hinv_apy_operator(ped, gtall, p, gall, 1:150; delta = 0.05, diag = :exact)
    x = randn(rng, N)
    @test op * x ≈ Ha * x
    @test diag(op) ≈ diag(Ha)
    @test_throws ArgumentError hinv_apy_operator(ped, gt, p, gen, core; diag = :none)
    @test_throws DimensionMismatch op * randn(rng, N + 1)
    # every genotyped animal in the core: P has no columns
    Ha = hinv_apy(ped, gtall, p, gall, gall; delta = 0.05)
    op = hinv_apy_operator(ped, gtall, p, gall, gall; delta = 0.05, diag = :exact)
    X = randn(rng, N, 3)
    @test op * X ≈ Ha * X
    @test diag(op) ≈ diag(Ha)
    # the threaded dense kernels against BLAS, also with fewer columns than
    # threads and with none
    for (r, c) in ((37, 53), (40, 1), (25, 0)), k in (1, 2, 3)
        A = randn(rng, r, c)
        x, z = randn(rng, r, k), randn(rng, c, k)
        @test RelationshipMatrices._dtmul!(zeros(c, k), A, x) ≈ A' * x
        @test RelationshipMatrices._dmul!(fill(NaN, r, k), A, z) ≈ A * z atol = 1e-12
        # Float32 matrix, Float64 sums: exact against the widened matrix
        A32 = Float32.(A)
        @test RelationshipMatrices._dtmul!(zeros(c, k), A32, x) ≈ Float64.(A32)' * x
        @test RelationshipMatrices._dmul!(fill(NaN, r, k), A32, z) ≈ Float64.(A32) * z atol = 1e-12
    end
    # dense blocks stored in Float32
    op64 = hinv_apy_operator(ped, gt, p, gen, core; delta = 0.05, diag = :exact)
    op32 = hinv_apy_operator(ped, gt, p, gen, core; delta = 0.05, diag = :exact,
                             dense_eltype = Float32)
    @test op32.P isa Matrix{Float32} && op32.Gcci isa Matrix{Float32}
    @test size(op32) == size(op64) && eltype(op32) == Float64
    @test diag(op32) == diag(op64)
    X = randn(rng, N, 3)
    sc = maximum(abs, op64 * X)
    @test maximum(abs, op32 * X - op64 * X) < 1e-5 * sc
    @test op32 * X[:, 2] ≈ (op32 * X)[:, 2]
    # still exactly linear and symmetric (Float64 sums of the rounded matrices)
    x, z = randn(rng, N), randn(rng, N)
    @test op32 * (2x + z) ≈ 2(op32 * x) + op32 * z rtol = 1e-12
    @test dot(z, op32 * x) ≈ dot(x, op32 * z) rtol = 1e-12
    @test_throws ArgumentError hinv_apy_operator(ped, gt, p, gen, core; dense_eltype = Float16)
end
