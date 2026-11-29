# Benchmark direct CSC `ainv` against the previous COO + `sparse(I, J, V)` path.
#
# Usage:
#   julia --startup-file=no --project=. bench/ainv-csc.jl 100000
#   julia --startup-file=no --project=. bench/ainv-csc.jl 1000000

using RelationshipMatrices
using Random, SparseArrays, Printf

function ainv_coo(sire::Vector{Int32}, dam::Vector{Int32})
    nid = length(sire)
    ped = (sire = sire, dam = dam)
    j = max(maximum(sire; init = 0), maximum(dam; init = 0)) + 1
    K = zeros(Float64, nid)
    copyto!(view(K, 1:j), RelationshipMatrices._nrm_diag(ped, j))
    max_entries = 9 * nid
    I = Int32[]; J = Int32[]; V = Float64[]
    sizehint!(I, max_entries); sizehint!(J, max_entries); sizehint!(V, max_entries)
    @inbounds for i = 1:nid
        s, d = Int(sire[i]), Int(dam[i])
        x = 1.0 - (s > 0 ? 0.25 * K[s] : 0.0) - (d > 0 ? 0.25 * K[d] : 0.0)
        a = 1.0 / x
        i32 = Int32(i)
        push!(I, i32); push!(J, i32); push!(V, a)
        if s > 0
            s32 = Int32(s)
            push!(I, i32); push!(J, s32); push!(V, -0.5 * a)
            push!(I, s32); push!(J, i32); push!(V, -0.5 * a)
            push!(I, s32); push!(J, s32); push!(V, 0.25 * a)
        end
        if d > 0
            d32 = Int32(d)
            push!(I, i32); push!(J, d32); push!(V, -0.5 * a)
            push!(I, d32); push!(J, i32); push!(V, -0.5 * a)
            push!(I, d32); push!(J, d32); push!(V, 0.25 * a)
        end
        if s > 0 && d > 0
            s32, d32 = Int32(s), Int32(d)
            push!(I, s32); push!(J, d32); push!(V, 0.25 * a)
            push!(I, d32); push!(J, s32); push!(V, 0.25 * a)
        end
    end
    return sparse(I, J, V, nid, nid)
end

function sim_ped(n::Int, ngen::Int = 10, nsires::Int = 100, ndams::Int = 2000; seed::Int = 42)
    rng = MersenneTwister(seed)
    per = n ÷ ngen
    sire = zeros(Int32, n)
    dam = zeros(Int32, n)
    for g = 2:ngen
        lo = (g - 1) * per + 1
        hi = g == ngen ? n : g * per
        prev_lo = (g - 2) * per + 1
        prev_hi = (g - 1) * per
        ns = min(nsires, (prev_hi - prev_lo + 1) ÷ 2)
        nd = min(ndams, prev_hi - prev_lo + 1 - ns)
        s_pool = prev_lo:(prev_lo + ns - 1)
        d_pool = (prev_lo + ns):(prev_lo + ns + nd - 1)
        @inbounds for i = lo:hi
            sire[i] = Int32(rand(rng, s_pool))
            dam[i] = Int32(rand(rng, d_pool))
        end
    end
    return sire, dam
end

function run_bench(n::Int; reps::Int = 3)
    println("host=$(gethostname()) julia=$(VERSION) threads=$(Threads.nthreads()) N=$n")
    s, d = sim_ped(n)
    # Warm-up
    A_csc = ainv(s, d)
    A_coo = ainv_coo(s, d)
    exact = (A_csc == A_coo) && (A_csc.nzval == A_coo.nzval)
    println("exact_equal=$exact nnz=$(nnz(A_csc))")
    exact || error("CSC and COO results differ!")

    t_csc = Float64[]; b_csc = Int[]
    t_coo = Float64[]; b_coo = Int[]
    for _ = 1:reps
        GC.gc()
        r1 = @timed ainv(s, d)
        push!(t_csc, r1.time); push!(b_csc, r1.bytes)
        GC.gc()
        r2 = @timed ainv_coo(s, d)
        push!(t_coo, r2.time); push!(b_coo, r2.bytes)
    end
    @printf "CSC (direct): min %.3f s (med %.3f s), alloc %.1f MiB\n" minimum(t_csc) sort(t_csc)[cld(reps,2)] minimum(b_csc) / 2^20
    @printf "COO (sparse): min %.3f s (med %.3f s), alloc %.1f MiB\n" minimum(t_coo) sort(t_coo)[cld(reps,2)] minimum(b_coo) / 2^20
    @printf "speedup: %.2fx, alloc ratio: %.2fx\n" (minimum(t_coo) / minimum(t_csc)) (minimum(b_coo) / minimum(b_csc))
end

n = isempty(ARGS) ? 100_000 : parse(Int, ARGS[1])
run_bench(n)
