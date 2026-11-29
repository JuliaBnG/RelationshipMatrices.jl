# Direct CSC assembly in `ainv`: exact equality (`==`) against COO reference.

function _ainv_coo_ref(sire::AbstractVector{<:Integer}, dam::AbstractVector{<:Integer})
    nid = length(sire)
    ped = (sire = Int32.(sire), dam = Int32.(dam))
    j = max(maximum(sire; init = 0), maximum(dam; init = 0)) + 1
    K = zeros(Float64, nid)
    copyto!(view(K, 1:j), RelationshipMatrices._nrm_diag(ped, j))
    I = Int32[]
    J = Int32[]
    V = Float64[]
    sizehint!(I, 9 * nid)
    sizehint!(J, 9 * nid)
    sizehint!(V, 9 * nid)
    for i = 1:nid
        s, d = Int(sire[i]), Int(dam[i])
        x = 1.0 - (s > 0 ? 0.25 * K[s] : 0.0) - (d > 0 ? 0.25 * K[d] : 0.0)
        a = 1.0 / x
        push!(I, Int32(i)); push!(J, Int32(i)); push!(V, a)
        if s > 0
            push!(I, Int32(i)); push!(J, Int32(s)); push!(V, -0.5 * a)
            push!(I, Int32(s)); push!(J, Int32(i)); push!(V, -0.5 * a)
            push!(I, Int32(s)); push!(J, Int32(s)); push!(V, 0.25 * a)
        end
        if d > 0
            push!(I, Int32(i)); push!(J, Int32(d)); push!(V, -0.5 * a)
            push!(I, Int32(d)); push!(J, Int32(i)); push!(V, -0.5 * a)
            push!(I, Int32(d)); push!(J, Int32(d)); push!(V, 0.25 * a)
        end
        if s > 0 && d > 0
            push!(I, Int32(s)); push!(J, Int32(d)); push!(V, 0.25 * a)
            push!(I, Int32(d)); push!(J, Int32(s)); push!(V, 0.25 * a)
        end
    end
    return sparse(I, J, V, nid, nid)
end

function _sim_pedigree(n::Int, ngen::Int, nsires::Int, ndams::Int, rng::AbstractRNG)
    per = n ÷ ngen
    sire = zeros(Int32, n)
    dam = zeros(Int32, n)
    # Generation 1: founders (1:per)
    for g = 2:ngen
        lo = (g - 1) * per + 1
        hi = g == ngen ? n : g * per
        prev_lo = (g - 2) * per + 1
        prev_hi = (g - 1) * per
        s_pool = prev_lo:(prev_lo + min(nsires, prev_hi - prev_lo + 1) - 1)
        d_pool = (prev_lo + min(nsires, (prev_hi - prev_lo) ÷ 2)):min(prev_hi, prev_lo + min(nsires, (prev_hi - prev_lo) ÷ 2) + ndams - 1)
        for i = lo:hi
            sire[i] = Int32(rand(rng, s_pool))
            dam[i] = Int32(rand(rng, d_pool))
        end
    end
    return sire, dam
end

@testset "Direct CSC assembly in ainv" begin
    # 1. Small pedigrees: inbreeding, missing parents, full sibs, single-parent, founders-only
    cases = [
        (Int32[0, 0, 0, 0], Int32[0, 0, 0, 0]),
        (Int32[0, 0, 1, 1, 3, 1, 5], Int32[0, 0, 2, 0, 4, 4, 6]),
        (Int32[0, 0, 1, 1, 1, 3, 3, 6], Int32[0, 0, 2, 2, 2, 4, 5, 7]), # full sibs + inbreeding
        (Int32[0, 0, 1, 0, 3, 5], Int32[0, 0, 0, 2, 4, 4]),             # half-known parents
    ]
    for (s, d) in cases
        A1 = ainv(s, d)
        Aref = _ainv_coo_ref(s, d)
        @test A1 isa SparseMatrixCSC{Float64, Int32}
        @test A1 == Aref
        @test A1.colptr == Aref.colptr
        @test A1.rowval == Aref.rowval
        @test A1.nzval == Aref.nzval
    end

    # 2. High-degree sire (> 32 offspring, exercises merge-sort path + full-sib duplicates)
    rng = MersenneTwister(2026)
    s_hi = vcat(Int32[0, 0, 0, 0], fill(Int32(1), 80), Int32.(rand(rng, 1:40, 60)))
    d_hi = vcat(Int32[0, 0, 0, 0], Int32.(rand(rng, 2:4, 80)), Int32.(rand(rng, 41:84, 60)))
    A_hi = ainv(s_hi, d_hi)
    A_hi_ref = _ainv_coo_ref(s_hi, d_hi)
    @test A_hi == A_hi_ref
    @test A_hi.colptr == A_hi_ref.colptr
    @test A_hi.rowval == A_hi_ref.rowval
    @test A_hi.nzval == A_hi_ref.nzval

    # 3. 10^5-animal simulated pedigree with inbreeding and full sibs
    s100k, d100k = _sim_pedigree(100_000, 10, 50, 500, MersenneTwister(42))
    A100k = ainv(s100k, d100k)
    A100k_ref = _ainv_coo_ref(s100k, d100k)
    @test A100k == A100k_ref
    @test A100k.colptr == A100k_ref.colptr
    @test A100k.rowval == A100k_ref.rowval
    @test A100k.nzval == A100k_ref.nzval
end
