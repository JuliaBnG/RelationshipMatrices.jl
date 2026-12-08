# The original Meuwissen-Luo (1992) algorithm and the simulated pedigrees
# used by the scripts in this folder.
using Random

# ---------------------------------------------------------------------------
# Original Meuwissen & Luo (1992, GSE 24:305-313), as published: F(0) = -1,
# ancestors of i kept in a list sorted by decreasing id via `point`, each new
# ancestor inserted by walking the list; full sibs reuse F only if they are
# consecutive in the pedigree.
function ml1992(sire::Vector{Int}, dam::Vector{Int})
    n = length(sire)
    F = zeros(n + 1)            # F[1] is animal 0, F = -1
    F[1] = -1.0
    L = zeros(n + 1)
    D = zeros(n + 1)
    point = zeros(Int, n + 1)   # point[j+1]: next (smaller) ancestor after j
    for i = 1:n
        s, d = sire[i], dam[i]
        D[i+1] = 0.5 - 0.25 * (F[s+1] + F[d+1])
        if i > 1 && s == sire[i-1] && d == dam[i-1]
            F[i+1] = F[i]
            continue
        end
        if s == 0 || d == 0
            F[i+1] = 0.0
            continue
        end
        fi = -1.0
        L[i+1] = 1.0
        j = i
        while j != 0
            k, l = sire[j], dam[j]
            if k != 0
                # insert k into the list starting at j, kept in decreasing order
                kk = j
                while point[kk+1] > k
                    kk = point[kk+1]
                end
                if point[kk+1] != k
                    point[k+1] = point[kk+1]
                    point[kk+1] = k
                end
                L[k+1] += 0.5 * L[j+1]
            end
            if l != 0
                kk = j
                while point[kk+1] > l
                    kk = point[kk+1]
                end
                if point[kk+1] != l
                    point[l+1] = point[kk+1]
                    point[kk+1] = l
                end
                L[l+1] += 0.5 * L[j+1]
            end
            fi += L[j+1]^2 * D[j+1]
            L[j+1] = 0.0
            jj = j
            j = point[j+1]
            point[jj+1] = 0
        end
        F[i+1] = fi
    end
    return F[2:end] .+ 1.0       # A_ii = 1 + F_i
end

# ---------------------------------------------------------------------------
# Pedigrees: discrete generations of `ng` animals (half males), parents drawn
# from the last `back` generations of each sex, `nsire` sires per generation;
# a fraction `pu` of parents unknown. Rows sorted by generation (parents first).
function pedigree(ngen, ng; nsire = max(1, ng ÷ 20), back = 1, pu = 0.02, rng = Xoshiro(1))
    sire, dam = zeros(Int, ng), zeros(Int, ng)   # generation 0: founders
    gens = [collect(1:ng)]
    for g = 1:ngen
        pool = reduce(vcat, gens[max(1, end - back + 1):end])
        males = filter(isodd, pool)
        females = filter(iseven, pool)
        sires = rand(rng, males, min(nsire, length(males)))
        start = length(sire)
        for k = 1:ng
            s = rand(rng) < pu ? 0 : rand(rng, sires)
            d = rand(rng) < pu ? 0 : rand(rng, females)
            push!(sire, s); push!(dam, d)
        end
        push!(gens, collect(start+1:start+ng))
    end
    # dams grouped: give consecutive full sibs a chance (sort within generation)
    return sire, dam
end

