# nrm_diag by sire (Colleau / Meuwissen-Luo hybrid) against the dense A and
# against the Meuwissen-Luo heap implementation it replaced.
@testset "nrm_diag by sire" begin
    RM = RelationshipMatrices
    # discrete generations of ng, parents from the last `back` generations,
    # `nsire` sires per generation, a fraction of unknown parents
    function simped(ngen, ng, back, nsire, rng)
        sire, dam = zeros(Int, ng), zeros(Int, ng)
        gens = [collect(1:ng)]
        for g = 1:ngen
            pool = reduce(vcat, gens[max(1, end - back + 1):end])
            males, females = filter(isodd, pool), filter(iseven, pool)
            sires = rand(rng, males, min(nsire, length(males)))
            st = length(sire)
            for _ = 1:ng
                push!(sire, rand(rng) < 0.03 ? 0 : rand(rng, sires))
                push!(dam, rand(rng) < 0.03 ? 0 : rand(rng, females))
            end
            push!(gens, collect(st+1:st+ng))
        end
        return (sire = sire, dam = dam)
    end
    rng = Xoshiro(20261208)
    # few sires with many mates (forward pass), many sires with few mates
    # (per-mate traces), deep and overlapping generations
    for (ngen, ng, back, nsire) in [(30, 80, 1, 4), (40, 40, 3, 2), (8, 300, 2, 150),
                                    (15, 120, 2, 60), (6, 400, 1, 20)]
        p = simped(ngen, ng, back, nsire, rng)
        a = diag(nrm(p))
        k = nrm_diag(p)
        @test maximum(abs, k - a) < 1e-12
        @test maximum(abs, k - RM._meuwissen_luo(p.sire, p.dam, length(p.sire))) < 1e-12
        @test nrm_diag(p; m = 100) == k[1:100]
        @test inv(nrm(p)) ≈ Matrix(ainv(p))
    end
    # selfing, one unknown parent, repeated full sibs out of order
    p = (sire = [0, 0, 1, 3, 3, 0, 4, 5, 4, 5], dam = [0, 0, 1, 2, 3, 2, 6, 5, 6, 5])
    @test nrm_diag(p) ≈ diag(nrm(p))
    @test nrm_diag(p)[3] == 1.5
    @test nrm_diag((sire = Int[], dam = Int[])) == Float64[]
    @test nrm_diag((sire = [0, 0], dam = [0, 0])) == [1.0, 1.0]
end
