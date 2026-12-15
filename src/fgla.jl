# FGla: IBD relationships from pedigree and SNP genotypes by linkage analysis
# (Meuwissen, Yu and Berg 2025). Written from the method and Meuwissen's
# FGla.jl script (github.com/theomeuwissen/FGla), whose steps and constants
# it follows; with the same random numbers it gives the same matrix.

"""
    segregation_indicators(ped, gt, genotyped, pos; error_rate = 0.05,
                           recomb = nothing, max_switches = 10) -> Matrix{Int8}

Segregation indicators of every gamete of `ped` along one chromosome, from
SNP genotypes, as the first step of FGla (Meuwissen, Yu and Berg 2025).

Column `2i - 1` is the gamete animal `i` received from its sire, column `2i`
the one from its dam. Entry 1 means that at this SNP the gamete carries the
parent's paternal allele, 2 the parent's maternal allele, and 0 unknown.

1. A heterozygous animal is phased where a genotyped parent is homozygous,
   except when both parents are homozygous for the same allele.
2. A gamete gets an indicator at a SNP where its parent is heterozygous and
   phased and the animal's allele from that parent is known (the animal is
   homozygous or phased).
3. Each gamete with at least one indicator is filled in along the
   chromosome by the Viterbi path of a two-state hidden Markov model, with
   switch probability `recomb` between adjacent SNPs and probability
   `error_rate` that an indicator is wrong. A gamete whose path switches more
   than `max_switches` times is reset to unknown.

# Arguments
- `ped`: pedigree table meeting the requirements of [`validate_pedigree`](@ref).
- `gt`: genotypes, SNPs × genotyped animals, coded 0, 1, 2 (copies of the
  second allele). Missing genotypes are not supported.
- `genotyped`: the pedigree row of each column of `gt`.
- `pos`: positions of the SNPs on one chromosome, in base pairs, in order.
- `recomb`: switch probability between adjacent SNPs. The default,
  `(pos[end] - pos[1]) / nsnp / 1e8`, assumes 1 cM per Mb, as FGla does.

Several chromosomes are handled one at a time; FGla is confused by the
apparent recombinations between chromosomes.

See also [`founder_alleles`](@ref) and [`fgla`](@ref).
"""
function segregation_indicators(ped, gt::AbstractMatrix{<:Integer},
        genotyped::AbstractVector{<:Integer}, pos::AbstractVector{<:Real};
        error_rate::Real = 0.05, recomb::Union{Nothing,Real} = nothing,
        max_switches::Integer = 10)
    validate_pedigree(ped)
    N = _nrows(ped)
    sire, dam = _column(ped, :sire), _column(ped, :dam)
    nsnp, ng = size(gt)
    nsnp > 0 || throw(ArgumentError("gt has no SNPs"))
    length(genotyped) == ng ||
        throw(DimensionMismatch("gt has $ng columns, genotyped $(length(genotyped)) animals"))
    length(pos) == nsnp ||
        throw(DimensionMismatch("gt has $nsnp SNPs, pos $(length(pos)) positions"))
    issorted(pos) || throw(ArgumentError("pos must be in increasing order"))
    all(g -> 0 ≤ g ≤ 2, gt) || throw(ArgumentError("genotypes must be coded 0, 1 or 2"))
    r = recomb === nothing ? (pos[end] - pos[1]) / nsnp / 1e8 : Float64(recomb)
    0 ≤ r ≤ 0.5 || throw(ArgumentError("recomb must be in [0, 0.5], got $r"))
    0 ≤ error_rate < 0.5 || throw(ArgumentError("error_rate must be in [0, 0.5)"))
    gix = zeros(Int, N)
    for (k, a) in enumerate(genotyped)
        1 ≤ a ≤ N || throw(ArgumentError("genotyped animal $a is not in the pedigree"))
        gix[a] == 0 || throw(ArgumentError("animal $a is genotyped twice"))
        gix[a] = k
    end
    gp(p) = p > 0 ? gix[p] : 0

    # 1. phase: paternal allele (1 or 2) of phased heterozygotes, else 0
    ph = zeros(Int8, nsnp, ng)
    @inbounds for k = 1:ng
        a = genotyped[k]
        s, d = gp(sire[a]), gp(dam[a])
        s == 0 && d == 0 && continue
        for j = 1:nsnp
            gt[j, k] == 1 || continue
            sh = s > 0 && gt[j, s] != 1
            dh = d > 0 && gt[j, d] != 1
            if sh && dh && gt[j, s] == gt[j, d]
                continue                     # Mendelian inconsistency
            elseif sh
                ph[j, k] = gt[j, s] == 0 ? 1 : 2
            elseif dh
                ph[j, k] = gt[j, d] == 0 ? 2 : 1
            end
        end
    end

    # 2. indicators where the parent is a phased heterozygote
    S = zeros(Int8, nsnp, 2N)
    @inbounds for k = 1:ng
        a = genotyped[k]
        s, d = gp(sire[a]), gp(dam[a])
        s > 0 && _fgla_indicate!(S, gt, ph, k, s, 2a - 1, false)
        d > 0 && _fgla_indicate!(S, gt, ph, k, d, 2a, true)
    end

    # 3. Viterbi paths, one gamete at a time
    cols = [h for h = 1:2N if any(!iszero, view(S, :, h))]
    isempty(cols) && return S
    chunks = Iterators.partition(cols, cld(length(cols), Threads.nthreads()))
    tasks = map(chunks) do chunk
        Threads.@spawn begin
            b1, b2 = Vector{Int8}(undef, nsnp), Vector{Int8}(undef, nsnp)
            for h in chunk
                s = view(S, :, h)
                _fgla_viterbi!(s, r, Float64(error_rate), b1, b2)
                nsw = 0
                for j = 2:nsnp
                    nsw += s[j] != s[j-1]
                end
                nsw > max_switches && fill!(s, 0)
            end
        end
    end
    foreach(wait, tasks)
    return S
end

# indicators of gamete column h of genotyped animal k, from its genotyped
# parent p; `maternal` says which of the animal's alleles came from p
function _fgla_indicate!(S, gt, ph, k, p, h, maternal)
    @inbounds for j in axes(gt, 1)
        (gt[j, p] == 1 && ph[j, p] > 0) || continue
        g = gt[j, k]
        if g != 1
            ca = g == 0 ? 1 : 2
        elseif ph[j, k] > 0
            ca = maternal ? 3 - ph[j, k] : Int(ph[j, k])
        else
            continue
        end
        S[j, h] = ca == ph[j, p] ? 1 : 2
    end
    return nothing
end

# most likely path of a two-state chain, in place; 0 in s is no observation.
# Ties go to state 1. Probabilities are rescaled by powers of 2, which is
# exact, so that long chromosomes do not underflow.
function _fgla_viterbi!(s, r, e, b1, b2)
    n = length(s)
    em(i, o) = o == 0 ? 1.0 : (o == i ? 1 - e : e)
    stay, move = 1 - r, r
    @inbounds begin
        v1, v2 = 0.5 * em(1, s[1]), 0.5 * em(2, s[1])
        for t = 2:n
            a, b = v1 * stay, v2 * move              # into state 1
            n1, b1[t] = a >= b ? (a, Int8(1)) : (b, Int8(2))
            a, b = v1 * move, v2 * stay              # into state 2
            n2, b2[t] = a >= b ? (a, Int8(1)) : (b, Int8(2))
            v1, v2 = n1 * em(1, s[t]), n2 * em(2, s[t])
            if max(v1, v2) < 0x1p-500
                v1, v2 = ldexp(v1, 500), ldexp(v2, 500)
            end
        end
        st = v1 >= v2 ? Int8(1) : Int8(2)
        s[n] = st
        for t = n-1:-1:1
            st = st == 1 ? b1[t+1] : b2[t+1]
            s[t] = st
        end
    end
    return s
end

"""
    founder_alleles(ped, S, ids; rng = Random.default_rng()) -> Matrix{UInt32}

Founder-allele labels of the two gametes of each animal in `ids`, at each
SNP, given segregation indicators `S` (SNPs × 2N, as from
[`segregation_indicators`](@ref)). Every gamete with an unknown parent is a
founder gamete with its own label. A gamete is traced back to a founder
gamete, following its indicator at each SNP or, where that is 0, a parent's
paternal or maternal gamete at random. Draws are made once per gamete and
SNP and shared by all animals that descend through it.

Column `2k - 1` holds the sire gamete of `ids[k]`, column `2k` the dam
gamete, so that [`irm`](@ref) of the result is the Gla matrix and the
fraction of SNPs where the two columns of an animal agree is its F.

The draws are made in FGla's order (SNP by SNP, then the gametes of the
sorted `ids` from the youngest), so with the same random number generator
in the same state the result is FGla's.
"""
function founder_alleles(ped, S::AbstractMatrix{<:Integer}, ids::AbstractVector{<:Integer};
        rng::AbstractRNG = default_rng())
    validate_pedigree(ped)
    N = _nrows(ped)
    sire, dam = _column(ped, :sire), _column(ped, :dam)
    nsnp = size(S, 1)
    size(S, 2) == 2N ||
        throw(DimensionMismatch("S has $(size(S, 2)) columns, the pedigree $(2N) gametes"))
    all(i -> 1 ≤ i ≤ N, ids) || throw(ArgumentError("ids must be in 1:$N"))
    parent(h) = isodd(h) ? sire[(h+1)>>1] : dam[h>>1]
    lab = zeros(UInt32, 2N)
    nf = UInt32(0)
    for h = 1:2N
        parent(h) == 0 && (lab[h] = (nf += one(UInt32)))
    end
    u = sort(unique(ids))
    g = vec([2a - b for b in (1, 0), a in u])
    L = Matrix{UInt32}(undef, nsnp, length(g))
    path, touched = Int[], Int[]
    @inbounds for j = 1:nsnp
        for x = length(g):-1:1
            h = g[x]
            if lab[h] == 0
                empty!(path)
                push!(path, h)
                cur = h
                while true
                    sj = S[j, cur]
                    sj == 0 && (sj = rand(rng, 1:2))
                    p = parent(cur)
                    cur = sj == 1 ? 2p - 1 : 2p
                    if lab[cur] != 0
                        l = lab[cur]
                        for q in path
                            lab[q] = l
                            push!(touched, q)
                        end
                        break
                    end
                    push!(path, cur)
                end
            end
            L[j, x] = lab[h]
        end
        for q in touched
            lab[q] = 0
        end
        empty!(touched)
    end
    at = Dict(a => k for (k, a) in enumerate(u))
    out = Matrix{UInt32}(undef, nsnp, 2length(ids))
    for (k, a) in enumerate(ids)
        q = at[a]
        out[:, 2k-1] = view(L, :, 2q - 1)
        out[:, 2k] = view(L, :, 2q)
    end
    return out
end

"""
    fgla(ped, gt, genotyped, pos; ids = genotyped, rng = Random.default_rng(),
         T = Float64, error_rate = 0.05, recomb = nothing, max_switches = 10) -> Matrix{T}

The IBD relationship matrix Gla of `ids` from pedigree and SNP genotypes of
one chromosome by linkage analysis (FGla; Meuwissen, Yu and Berg 2025):
[`segregation_indicators`](@ref), then one draw of
[`founder_alleles`](@ref), then [`irm`](@ref). The diagonal is 1 + F.

Linkage analysis needs at least three generations of genotyped animals:
two to phase a parent and one more to see which of its alleles it passed
on. Where indicators are unknown, Gla falls back to random Mendelian
sampling, so it is one realisation, not an expectation; use `rng` to make it
reproducible. For several chromosomes, compute Gla per chromosome and
average, weighted by length or number of SNPs.
"""
function fgla(ped, gt::AbstractMatrix{<:Integer}, genotyped::AbstractVector{<:Integer},
        pos::AbstractVector{<:Real}; ids::AbstractVector{<:Integer} = genotyped,
        rng::AbstractRNG = default_rng(), T::Type{<:AbstractFloat} = Float64,
        error_rate::Real = 0.05, recomb::Union{Nothing,Real} = nothing,
        max_switches::Integer = 10)
    S = segregation_indicators(ped, gt, genotyped, pos; error_rate, recomb, max_switches)
    return irm(founder_alleles(ped, S, ids; rng); T)
end
