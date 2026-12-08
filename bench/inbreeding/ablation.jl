# Verify RelationshipMatrices' Meuwissen–Luo inbreeding (heap version) and
# ainv against a dense reference, and time it against the original 1992
# algorithm (ordered linked list of ancestors, consecutive full sibs only).
using RelationshipMatrices, LinearAlgebra, SparseArrays, Random, Printf, Statistics

include(joinpath(@__DIR__, "ml1992.jl"))

# The Meuwissen-Luo heap engine of nrm_diag up to 0.7.13 (kept in the package).
heap_ml(p) = RelationshipMatrices._meuwissen_luo(p.sire, p.dam, length(p.sire))

ped(s, d) = (sire = s, dam = d)
const RM = RelationshipMatrices

# ML1992 linked list, but full sibs from a Dict (any order), as RM does.
function ml1992_dict(sire::Vector{Int}, dam::Vector{Int})
    n = length(sire)
    F = zeros(n + 1); F[1] = -1.0
    L = zeros(n + 1); D = zeros(n + 1); point = zeros(Int, n + 1)
    fam = Dict{Tuple{Int,Int},Float64}()
    for i = 1:n
        s, d = sire[i], dam[i]
        D[i+1] = 0.5 - 0.25 * (F[s+1] + F[d+1])
        if s == 0 || d == 0
            F[i+1] = 0.0; continue
        end
        f = get(fam, (s, d), NaN)
        if !isnan(f)
            F[i+1] = f; continue
        end
        fi = -1.0; L[i+1] = 1.0; j = i
        while j != 0
            for k in (sire[j], dam[j])
                k == 0 && continue
                kk = j
                while point[kk+1] > k; kk = point[kk+1]; end
                if point[kk+1] != k
                    point[k+1] = point[kk+1]; point[kk+1] = k
                end
                L[k+1] += 0.5 * L[j+1]
            end
            fi += L[j+1]^2 * D[j+1]; L[j+1] = 0.0
            jj = j; j = point[j+1]; point[jj+1] = 0
        end
        F[i+1] = fi; fam[(s, d)] = fi
    end
    return F[2:end] .+ 1.0
end

# RM's heap version without the full-sib cache.
function heap_nocache(sire::AbstractVector{<:Integer}, dam::AbstractVector{<:Integer}, N::Int)
    K = Vector{Float64}(undef, N); D = Vector{Float64}(undef, N)
    L = zeros(Float64, N); queued = falses(N); heap = Int32[]
    @inbounds for i = 1:N
        s, d = Int32(sire[i]), Int32(dam[i])
        D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))
        if s == 0 || d == 0
            K[i] = 1.0; continue
        end
        acc = 0.0; L[i] = 1.0
        RM._heap_push!(heap, Int32(i))
        while !isempty(heap)
            j = RM._heap_pop!(heap); r = L[j]; L[j] = 0.0; queued[j] = false
            acc += r * r * D[j]
            for p in (Int32(sire[j]), Int32(dam[j]))
                p > 0 || continue
                L[p] += 0.5 * r
                if !queued[p]
                    queued[p] = true; RM._heap_push!(heap, p)
                end
            end
        end
        K[i] = acc
    end
    return K
end

# Make full sibs adjacent: sort each generation's block by (sire, dam).
function sibs_adjacent(s, d, ng)
    s2, d2 = copy(s), copy(d)
    for st = ng+1:ng:length(s)
        r = st:min(st + ng - 1, length(s))
        o = sortperm(collect(zip(s[r], d[r])))
        s2[r] = s[r][o]; d2[r] = d[r][o]
    end
    return s2, d2
end

println("Threads: ", Threads.nthreads()); flush(stdout)
let (s, d) = pedigree(5, 50; rng = Xoshiro(1))
    ml1992(s, d); ml1992_dict(s, d); heap_nocache(s, d, length(s)); heap_ml(ped(s, d))
end
@printf("%-26s %-9s %9s %8s %9s %9s %9s %9s %9s\n", "pedigree", "order", "N", "families",
    "ML92 s", "ML92+dict", "heap-noc", "RM", "max|Δ|"); flush(stdout)
for (lab, ngen, ng, back, nsire) in [
        ("20 gen × 5k, 50 sires", 20, 5_000, 1, 50),
        ("deep 100 gen × 300", 100, 300, 1, 10),
    ]
    s0, d0 = pedigree(ngen, ng; back, nsire, rng = Xoshiro(7))
    for (ord, (s, d)) in (("random", (s0, d0)), ("sibs-adj", sibs_adjacent(s0, d0, ng)))
        nfam = length(unique(zip(s, d)))
        t1 = @elapsed k1 = ml1992(s, d)
        t2 = @elapsed k2 = ml1992_dict(s, d)
        t3 = @elapsed k3 = heap_nocache(s, d, length(s))
        t4 = @elapsed k4 = heap_ml(ped(s, d))
        δ = maximum(maximum(abs, k - k4) for k in (k1, k2, k3))
        @printf("%-26s %-9s %9d %8d %9.3f %9.3f %9.3f %9.3f %9.1e\n", lab, ord, length(s), nfam,
            t1, t2, t3, t4, δ); flush(stdout)
    end
end
