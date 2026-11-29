"""
    _allele_frequencies_from_chunks(chunks::Vector{UInt64}, nlc::Int, nhp::Int) -> Vector{Float64}

Calculate allele frequencies across `nhp` haplotypes for `nlc` loci directly from packed `UInt64` chunks.
"""
function _allele_frequencies_from_chunks(chunks::Vector{UInt64}, nlc::Int, nhp::Int)
    w = cld(nlc, 64)
    counts = zeros(Int, nlc)
    rem = nlc % 64
    last_mask = rem == 0 ? typemax(UInt64) : (UInt64(1) << rem) - UInt64(1)

    # Each task owns the 64 loci of word k, so counts never collide
    Threads.@threads for k in 1:w
        mask = k == w ? last_mask : typemax(UInt64)
        base_locus = (k - 1) * 64
        for c in 1:nhp
            word = chunks[(c - 1) * w + k] & mask
            while word != 0
                counts[base_locus + trailing_zeros(word) + 1] += 1
                word &= word - 1
            end
        end
    end

    return counts ./ nhp
end

"""
    _build_keep_mask(nlc::Int, p::Vector{Float64}, maf::Float64, loci_subset) -> Vector{UInt64}

Construct a bitmask of length `cld(nlc, 64)` indicating which loci should be retained.
"""
function _build_keep_mask(nlc::Int, p::Vector{Float64}, maf::Float64, loci_subset=nothing)
    w = cld(nlc, 64)
    mask = zeros(UInt64, w)

    # Initialize with polymorphic loci within MAF bounds
    for l in 1:nlc
        freq = p[l]
        if 0.0 < freq < 1.0 && min(freq, 1.0 - freq) >= maf
            k = (l - 1) ÷ 64 + 1
            b = (l - 1) % 64
            mask[k] |= (UInt64(1) << b)
        end
    end

    # If an explicit subset of loci is given (e.g. from LocusSet), apply it
    if loci_subset !== nothing
        subset_mask = zeros(UInt64, w)
        for loc in loci_subset
            1 <= loc <= nlc || throw(ArgumentError("locus $loc is not in 1:$nlc"))
            k = (loc - 1) ÷ 64 + 1
            b = (loc - 1) % 64
            subset_mask[k] |= (UInt64(1) << b)
        end
        for k in 1:w
            mask[k] &= subset_mask[k]
        end
    end

    # Ensure padding bits beyond nlc are masked out
    rem = nlc % 64
    if rem != 0
        last_word_mask = (UInt64(1) << rem) - UInt64(1)
        mask[w] &= last_word_mask
    end

    return mask
end

# Allele frequencies only at sorted unique `locs` (1-based) from packed chunks.
# Each thread scans a contiguous block of haplotypes sequentially (ascending word order).
function _allele_frequencies_at_loci(
    chunks::Vector{UInt64},
    w::Int,
    nhp::Int,
    locs::Vector{Int},
)
    m = length(locs)
    src_w = Vector{Int}(undef, m)
    src_b = Vector{Int}(undef, m)
    @inbounds for j in 1:m
        loc = locs[j] - 1
        src_w[j] = (loc >>> 6) + 1
        src_b[j] = loc & 63
    end
    nt = max(1, min(Threads.nthreads(), nhp))
    partials = [zeros(Int, m) for _ in 1:nt]
    Threads.@threads for t in 1:nt
        lo = ((t - 1) * nhp) ÷ nt + 1
        hi = (t * nhp) ÷ nt
        cnt = partials[t]
        @inbounds for c in lo:hi
            off = (c - 1) * w
            for j in 1:m
                cnt[j] += Int((chunks[off + src_w[j]] >>> src_b[j]) & UInt64(1))
            end
        end
    end
    total = partials[1]
    @inbounds for t in 2:nt
        p_t = partials[t]
        for j in 1:m
            total[j] += p_t[j]
        end
    end
    return total ./ nhp
end

# Pack the retained loci `kept` (sorted ascending, 1-based) into contiguous
# UInt64 words of width `cld(length(kept), 64)` per haplotype.
function _compact_haplotype_chunks(
    chunks::Vector{UInt64},
    w::Int,
    nhp::Int,
    kept::Vector{Int},
)
    m = length(kept)
    w_sub = cld(m, 64)
    src_w = Vector{Int}(undef, m)
    src_b = Vector{Int}(undef, m)
    @inbounds for j in 1:m
        loc = kept[j] - 1
        src_w[j] = (loc >>> 6) + 1
        src_b[j] = loc & 63
    end
    packed = Vector{UInt64}(undef, w_sub * nhp)
    Threads.@threads for c in 1:nhp
        off_src = (c - 1) * w
        off_dst = (c - 1) * w_sub
        @inbounds for kw in 1:w_sub
            base = (kw - 1) * 64
            hi = min(64, m - base)
            word = UInt64(0)
            for b in 0:(hi - 1)
                j = base + b + 1
                bit = (chunks[off_src + src_w[j]] >>> src_b[j]) & UInt64(1)
                word |= bit << b
            end
            packed[off_dst + kw] = word
        end
    end
    return packed
end

# Shared VanRaden 1 bit-parallel popcount kernel on already-masked/compacted chunks.
function _grm_from_packed(
    packed_chunks::Vector{UInt64},
    n_eff::Int,
    w_eff::Int,
    nid::Int,
    q_eff::Vector{Float64},
    delta::Real,
    ::Type{T},
) where {T<:AbstractFloat}
    d_acc = 0.0
    @inbounds for l in 1:n_eff
        freq = q_eff[l]
        d_acc += freq * (1.0 - freq)
    end
    d = T(2.0 * d_acc)

    # Centering term c1[i] = 2 * sum_l (dosage[i, l] * q[l])
    c1 = zeros(T, nid)
    Threads.@threads for i in 1:nid
        off_a = (2i - 2) * w_eff
        off_b = (2i - 1) * w_eff
        acc_c1 = 0.0
        @inbounds for k in 1:w_eff
            m_a = packed_chunks[off_a + k]
            m_b = packed_chunks[off_b + k]
            if (m_a | m_b) != 0
                base_l = (k - 1) * 64
                for b in 0:63
                    l = base_l + b + 1
                    if l <= n_eff
                        dosage = Float64((m_a >> b) & 1) + Float64((m_b >> b) & 1)
                        if dosage != 0.0
                            acc_c1 += dosage * q_eff[l]
                        end
                    end
                end
            end
        end
        c1[i] = T(2.0 * acc_c1)
    end
    c2 = T(4.0 * dot(q_eff, q_eff))

    G = Matrix{T}(undef, nid, nid)
    blend = delta > 0.0
    one_minus_d, tdelta = one(T) - T(delta), T(delta)

    _foreach_upper_pair(nid, 2w_eff * sizeof(UInt64)) do i, j
        off_ia, off_ib = (2i - 2) * w_eff, (2i - 1) * w_eff
        off_ja, off_jb = (2j - 2) * w_eff, (2j - 1) * w_eff

        dot_count = 0
        @inbounds @simd for k in 1:w_eff
            wa_i = packed_chunks[off_ia + k]
            wb_i = packed_chunks[off_ib + k]
            wa_j = packed_chunks[off_ja + k]
            wb_j = packed_chunks[off_jb + k]

            dot_count += count_ones(wa_i & wa_j) +
                         count_ones(wa_i & wb_j) +
                         count_ones(wb_i & wa_j) +
                         count_ones(wb_i & wb_j)
        end
        g = (T(dot_count) - c1[i] - c1[j] + c2) / d
        if blend
            g = one_minus_d * g
            i == j && (g += tdelta)
        end
        G[i, j] = g
        G[j, i] = g
    end

    return G
end

"""
    _grm_from_haplotype_chunks(
        chunks::Vector{UInt64},
        nlc::Int,
        nhp::Int;
        p::Union{Nothing, AbstractVector{<:Real}} = nothing,
        maf::Float64 = 0.0,
        loci = nothing,
        T::Type{<:AbstractFloat} = Float64,
    ) -> Matrix{T}

Fast bit-parallel calculation of the Genomic Relationship Matrix (GRM) directly from packed
`Haplotype` BitMatrix chunks using 4-way CPU popcount instructions per pair.
When `loci` is supplied, the selected polymorphic loci are compacted into contiguous
64-bit words first so the pairwise popcount kernel scales with `length(loci)` rather than `nlc`.
"""
function _grm_from_haplotype_chunks(
    chunks::Vector{UInt64},
    nlc::Int,
    nhp::Int;
    p::Union{Nothing, AbstractVector{<:Real}} = nothing,
    maf::Float64 = 0.0,
    loci = nothing,
    delta::Real = 0.0,
    T::Type{<:AbstractFloat} = Float64,
)
    iseven(nhp) || error("Number of haplotypes (nhp) must be even")
    0.0 <= delta < 1.0 || throw(ArgumentError("Blending parameter delta must be in [0, 1)"))
    nid = nhp ÷ 2
    w = cld(nlc, 64)

    if p !== nothing
        length(p) == nlc || error("Length of allele frequency vector ($(length(p))) does not match nlc ($nlc)")
    end

    # Fast compacted path when an explicit locus subset is requested:
    # validate/sort/deduplicate `loci`, compute frequencies only at those loci,
    # filter by MAF, and pack retained bits into cld(n_kept, 64) words.
    if loci !== nothing
        raw = Int[]
        for loc in loci
            1 <= loc <= nlc || throw(ArgumentError("locus $loc is not in 1:$nlc"))
            push!(raw, Int(loc))
        end
        sort!(raw)
        unique!(raw)
        isempty(raw) && error("No polymorphic loci retained after filtering")

        p_sub = if p === nothing
            _allele_frequencies_at_loci(chunks, w, nhp, raw)
        else
            Float64[p[l] for l in raw]
        end

        kept = Int[]
        q_sub = Float64[]
        sizehint!(kept, length(raw))
        sizehint!(q_sub, length(raw))
        @inbounds for j in eachindex(raw)
            freq = p_sub[j]
            if 0.0 < freq < 1.0 && min(freq, 1.0 - freq) >= maf
                push!(kept, raw[j])
                push!(q_sub, freq)
            end
        end
        isempty(kept) && error("No polymorphic loci retained after filtering")

        packed = _compact_haplotype_chunks(chunks, w, nhp, kept)
        return _grm_from_packed(packed, length(kept), cld(length(kept), 64), nid, q_sub, delta, T)
    end

    # Full-genome path (loci === nothing)
    p_vec = p === nothing ? _allele_frequencies_from_chunks(chunks, nlc, nhp) : Float64.(p)
    keep_mask = _build_keep_mask(nlc, p_vec, maf, nothing)
    n_retained = sum(count_ones, keep_mask)
    n_retained == 0 && error("No polymorphic loci retained after filtering")

    masked_chunks = Vector{UInt64}(undef, w * nhp)
    Threads.@threads for c in 1:nhp
        off = (c - 1) * w
        @inbounds for k in 1:w
            masked_chunks[off + k] = chunks[off + k] & keep_mask[k]
        end
    end

    q = zeros(Float64, nlc)
    @inbounds for l in 1:nlc
        k = (l - 1) ÷ 64 + 1
        b = (l - 1) % 64
        if ((keep_mask[k] >> b) & 1) == 1
            q[l] = p_vec[l]
        end
    end

    return _grm_from_packed(masked_chunks, nlc, w, nid, q, delta, T)
end
