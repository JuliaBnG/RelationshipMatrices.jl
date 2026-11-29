# Benchmark packed `grm(H; loci)` with 50k loci selected from 1M loci.
#
# Usage:
#   julia --startup-file=no -t 8 --project=. bench/grm-compact-loci.jl [nid] [nlc] [nchip]

using RelationshipMatrices
using BnGStructs
using Random, LinearAlgebra, Printf

# Previous uncompacted path (kept here for direct before/after comparison).
function grm_uncompacted(h::Haplotype; p = nothing, maf::Float64 = 0.0, loci = nothing, delta::Real = 0.0)
    chunks, nlc, nhp = h.gt.chunks, h.nlc, h.nhp
    nid = nhp ÷ 2
    w = cld(nlc, 64)
    p_vec = p === nothing ? RelationshipMatrices._allele_frequencies_from_chunks(chunks, nlc, nhp) : Float64.(p)
    keep_mask = RelationshipMatrices._build_keep_mask(nlc, p_vec, maf, loci)
    masked = Vector{UInt64}(undef, w * nhp)
    Threads.@threads for c in 1:nhp
        off = (c - 1) * w
        @inbounds for k in 1:w
            masked[off + k] = chunks[off + k] & keep_mask[k]
        end
    end
    q = zeros(Float64, nlc)
    @inbounds for l in 1:nlc
        if ((keep_mask[(l - 1) ÷ 64 + 1] >> ((l - 1) % 64)) & 1) == 1
            q[l] = p_vec[l]
        end
    end
    return RelationshipMatrices._grm_from_packed(masked, nlc, w, nid, q, delta, Float64)
end

nid   = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 500
nlc   = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1_000_000
nchip = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 50_000

println("host=$(gethostname()) julia=$(VERSION) threads=$(Threads.nthreads()) nid=$nid nlc=$nlc nchip=$nchip")
rng = MersenneTwister(2026)
B = BitMatrix(rand(rng, Bool, nlc, 2nid))
H = BnGStructs.Haplotype(B)
chip = sort(randperm(rng, nlc)[1:nchip])

# Warm-up + exact check
G_new = grm(H; loci = chip)
G_old = grm_uncompacted(H; loci = chip)
maxdiff = maximum(abs.(G_new .- G_old))
println("exact_equal=$(G_new == G_old) max_abs_diff=$(maxdiff)")
maxdiff <= 1e-12 || error("Compacted and uncompacted results differ by $maxdiff!")

reps = 3
t_new = Float64[]; b_new = Int[]
t_old = Float64[]; b_old = Int[]
for _ = 1:reps
    GC.gc()
    r1 = @timed grm(H; loci = chip)
    push!(t_new, r1.time); push!(b_new, r1.bytes)
    GC.gc()
    r2 = @timed grm_uncompacted(H; loci = chip)
    push!(t_old, r2.time); push!(b_old, r2.bytes)
end
@printf "Compacted   (new): min %.3f s (med %.3f s), alloc %.1f MiB\n" minimum(t_new) sort(t_new)[2] minimum(b_new) / 2^20
@printf "Uncompacted (old): min %.3f s (med %.3f s), alloc %.1f MiB\n" minimum(t_old) sort(t_old)[2] minimum(b_old) / 2^20
@printf "speedup: %.2fx, alloc ratio: %.2fx\n" (minimum(t_old) / minimum(t_new)) (minimum(b_old) / minimum(b_new))
