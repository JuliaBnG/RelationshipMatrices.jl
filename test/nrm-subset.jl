# nrm(ped, ids) (pruned, blocked Colleau) against the dense A and the 0.7.14
# column-by-column engine.
@testset "nrm(ped, ids) blocked" begin
    RM = RelationshipMatrices
    rng = Xoshiro(20261208)
    function simped(ngen, ng, back, nsire)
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
    for (ngen, ng, back, nsire) in [(30, 60, 1, 4), (12, 150, 2, 40), (40, 30, 3, 2)]
        p = simped(ngen, ng, back, nsire)
        A = nrm(p)
        N = length(p.sire)
        for ids in (collect(N-99:N), sort(randperm(rng, N)[1:77]), randperm(rng, N)[1:41],
                    [5, N, 3, 3, N ÷ 2, 1], [N], collect(1:N))
            A22 = nrm(p, ids)
            @test maximum(abs, A22 - A[ids, ids]) < 1e-12
            @test issymmetric(A22)
            @test maximum(abs, A22 - RM._nrm_subset_colleau(p, ids, Float64)) < 1e-12
        end
        @test eltype(nrm(p, [1, N]; T = Float32)) == Float32
        @test nrm(p, [1, N]; T = Float32) ≈ Float32.(A[[1, N], [1, N]])
    end
    @test size(nrm((sire = [0, 0, 1], dam = [0, 0, 2]), Int[])) == (0, 0)
    @test_throws BoundsError nrm((sire = [0, 0, 1], dam = [0, 0, 2]), [4])
end
