# Inbreeding (diagonal of A) by several algorithms, for comparison: the
# exploration that led to nrm_diag 0.7.14 (adaptive2 is the method adopted,
# as RelationshipMatrices._inbreeding_by_sire).
#
#   ml1992      Meuwissen and Luo (1992) as published: sorted linked list of
#               ancestors, adjacent full sibs only.
#   heap_ml     Meuwissen-Luo with a binary heap and a full-sib cache over the
#               whole pedigree (nrm_diag up to 0.7.13).
#   colleau     Colleau's (2002) indirect method per sire (in the spirit of
#               Sargolzaei, Iwaisaki and Colleau 2005): A[s, mates] from one
#               backward pass q = L'e_s over 1:s and one forward pass
#               w = L(Dq) over lo:hi, the index range where q can be nonzero
#               up to the last mate. Animals are processed in blocks of equal
#               pedigree depth, so every ancestor's F is known.
#   hybrid      colleau for sires with at least `tmin` distinct mates in a
#               block, the heap per family for the others.
#   hybrid_t    hybrid, sires of a block spread over threads (each thread has
#               its own work arrays; results do not depend on the thread
#               count).
#
# All return K = 1 .+ F (the diagonal of A). Parents precede offspring;
# 0 is an unknown parent.

using RelationshipMatrices
const RMs = RelationshipMatrices

include(joinpath(@__DIR__, "ml1992.jl"))

# The Meuwissen-Luo heap engine of nrm_diag up to 0.7.13 (kept in the package).
heap_ml(p) = RelationshipMatrices._meuwissen_luo(p.sire, p.dam, length(p.sire))

# Pedigree depth: founders 1, else 1 + max(depth of the parents).
function depth_blocks(sire, dam)
    n = length(sire)
    g = zeros(Int32, n)
    @inbounds for i = 1:n
        s, d = sire[i], dam[i]
        g[i] = 1 + max(s > 0 ? g[s] : 0, d > 0 ? g[d] : 0)
    end
    order = sortperm(g; alg = Base.Sort.DEFAULT_STABLE)
    bounds = Int[1]
    @inbounds for k = 2:n
        g[order[k]] != g[order[k-1]] && push!(bounds, k)
    end
    push!(bounds, n + 1)
    return order, bounds
end

# Work arrays of one thread.
struct Work
    q::Vector{Float64}
    w::Vector{Float64}
    L::Vector{Float64}
    queued::BitVector
    heap::Vector{Int32}
end
Work(n) = Work(zeros(n), zeros(n), zeros(n), falses(n), Int32[])

# A[s, d] for every d in `mates` (sorted, unique) by Colleau's two passes.
function colleau_sire!(out, wk::Work, s, mates, sire, dam, D)
    q, w = wk.q, wk.w
    q[s] = 1.0
    lo = s
    @inbounds for j = s:-1:1
        qj = q[j]
        qj == 0.0 && continue
        lo = j
        p = sire[j]; p > 0 && (q[p] += 0.5qj)
        p = dam[j];  p > 0 && (q[p] += 0.5qj)
    end
    hi = mates[end]
    @inbounds for k = lo:hi
        uk = k <= s ? D[k] * q[k] : 0.0
        ps, pd = sire[k], dam[k]
        ws = ps >= lo ? w[ps] : 0.0
        wd = pd >= lo ? w[pd] : 0.0
        w[k] = uk + 0.5 * (ws + wd)
    end
    @inbounds for (m, d) in enumerate(mates)
        out[m] = w[d]
    end
    fill!(view(q, lo:s), 0.0)
    fill!(view(w, lo:hi), 0.0)
    return out
end

# A_ii of an offspring of (s, d), Meuwissen-Luo with a heap (as nrm_diag).
function heap_family!(wk::Work, i, sire, dam, D, K)
    L, queued, heap = wk.L, wk.queued, wk.heap
    s, d = sire[i], dam[i]
    D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))  # own entry
    acc = 0.0
    L[i] = 1.0
    RMs._heap_push!(heap, Int32(i))
    @inbounds while !isempty(heap)
        j = RMs._heap_pop!(heap)
        r = L[j]; L[j] = 0.0; queued[j] = false
        acc += r * r * D[j]
        for p in (Int32(sire[j]), Int32(dam[j]))
            p > 0 || continue
            L[p] += 0.5r
            if !queued[p]
                queued[p] = true
                RMs._heap_push!(heap, p)
            end
        end
    end
    return acc
end

# The offspring of one block grouped by sire: (sire, sorted unique mates,
# offspring and the index of their dam among the mates).
function sire_groups(order, lo, hi, sire, dam)
    ids = [order[k] for k = lo:hi if sire[order[k]] > 0 && dam[order[k]] > 0]
    sort!(ids; by = i -> (sire[i], dam[i]))
    groups = Tuple{Int,Vector{Int},Vector{Int}}[]
    a = 1
    while a <= length(ids)
        s = sire[ids[a]]
        b = a
        while b < length(ids) && sire[ids[b+1]] == s
            b += 1
        end
        offs = ids[a:b]
        push!(groups, (s, unique(dam[offs]), offs))
        a = b + 1
    end
    return groups
end

function process_group!(K, wk, buf, s, mates, offs, sire, dam, D, tmin, fam_k)
    if length(mates) >= tmin
        resize!(buf, length(mates))
        colleau_sire!(buf, wk, s, mates, sire, dam, D)
        @inbounds for i in offs
            m = searchsortedfirst(mates, dam[i])
            K[i] = 1.0 + 0.5 * buf[m]
        end
    else
        last = (0, 0); kv = 0.0
        @inbounds for i in offs        # offs sorted by dam: full sibs adjacent
            key = (Int(sire[i]), Int(dam[i]))
            if key != last
                kv = heap_family!(wk, i, sire, dam, D, K)
                last = key
            end
            K[i] = kv
        end
    end
end

function inbreeding_blocks(sire, dam; tmin = 1, threaded = false)
    n = length(sire)
    K = ones(n)
    D = zeros(n)
    order, bounds = depth_blocks(sire, dam)
    nt = threaded ? Threads.nthreads() : 1
    works = [Work(n) for _ = 1:nt]
    bufs = [Float64[] for _ = 1:nt]
    for b = 1:length(bounds)-1
        lo, hi = bounds[b], bounds[b+1] - 1
        groups = sire_groups(order, lo, hi, sire, dam)
        if threaded && length(groups) > 1
            Threads.@threads :static for t = 1:nt
                for gi = t:nt:length(groups)
                    s, mates, offs = groups[gi]
                    process_group!(K, works[t], bufs[t], s, mates, offs, sire, dam, D, tmin, nothing)
                end
            end
        else
            for (s, mates, offs) in groups
                process_group!(K, works[1], bufs[1], s, mates, offs, sire, dam, D, tmin, nothing)
            end
        end
        @inbounds for k = lo:hi            # Mendelian sampling variances of the block
            i = order[k]
            s, d = sire[i], dam[i]
            D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))
        end
    end
    return K
end

colleau(sire, dam) = inbreeding_blocks(sire, dam; tmin = 1)
hybrid(sire, dam; tmin = 4) = inbreeding_blocks(sire, dam; tmin)
hybrid_t(sire, dam; tmin = 4) = inbreeding_blocks(sire, dam; tmin, threaded = true)

# ---------------------------------------------------------------------------
# adaptive: per sire, trace the sire's ancestors with a heap (q = L[s, :] on
# them, and the oldest ancestor lo); then either
#   (a) Colleau's forward pass w = L(Dq) over lo:hi, cost ~ hi - lo, or
#   (b) per mate d, trace d's ancestors with a heap and sum L[d,j] D[j] q[j],
#       cost ~ a_d log a_d per mate,
# whichever is estimated cheaper (a_d estimated by a_s; κ weighs a heap step
# against a step of the contiguous forward loop).

struct AWork
    q::Vector{Float64}
    w::Vector{Float64}
    L::Vector{Float64}
    queued::BitVector
    heap::Vector{Int32}
    anc::Vector{Int32}
end
AWork(n) = AWork(zeros(n), zeros(n), zeros(n), falses(n), Int32[], Int32[])

# Heap trace from x: on return v holds L[x, j] for x and its ancestors, listed
# (descending) in `anc`.
function trace!(v, wk::AWork, x, sire, dam)
    queued, heap, anc = wk.queued, wk.heap, wk.anc
    empty!(anc)
    v[x] = 1.0
    RMs._heap_push!(heap, Int32(x)); queued[x] = true
    @inbounds while !isempty(heap)
        j = RMs._heap_pop!(heap); queued[j] = false
        push!(anc, j)
        r = v[j]
        for p in (Int32(sire[j]), Int32(dam[j]))
            p > 0 || continue
            v[p] += 0.5r
            if !queued[p]
                queued[p] = true
                RMs._heap_push!(heap, p)
            end
        end
    end
    return anc
end

function adaptive_sire!(out, wk::AWork, s, mates, sire, dam, D, κ)
    q, w, L = wk.q, wk.w, wk.L
    anc_s = copy(trace!(q, wk, s, sire, dam))       # q = L[s, :]
    a = length(anc_s)
    lo = Int(anc_s[end])
    hi = mates[end]
    m = length(mates)
    if hi - lo + 1 <= κ * m * a * log2(a + 2)
        @inbounds for j in anc_s
            q[j] *= D[j]                              # u = D q
        end
        @inbounds for k = lo:hi
            ps, pd = sire[k], dam[k]
            w[k] = q[k] + 0.5 * ((ps >= lo ? w[ps] : 0.0) + (pd >= lo ? w[pd] : 0.0))
        end
        @inbounds for (i, d) in enumerate(mates)
            out[i] = w[d]
        end
        fill!(view(w, lo:hi), 0.0)
    else
        @inbounds for (i, d) in enumerate(mates)
            anc_d = trace!(L, wk, d, sire, dam)       # L = L[d, :]
            acc = 0.0
            for j in anc_d
                acc += L[j] * D[j] * q[j]
                L[j] = 0.0
            end
            out[i] = acc
        end
    end
    @inbounds for j in anc_s
        q[j] = 0.0
    end
    return out
end

function inbreeding_adaptive(sire, dam; κ = 4.0, threaded = false)
    n = length(sire)
    K = ones(n)
    D = zeros(n)
    order, bounds = depth_blocks(sire, dam)
    nt = threaded ? Threads.nthreads() : 1
    works = [AWork(n) for _ = 1:nt]
    bufs = [Float64[] for _ = 1:nt]
    function run!(t, s, mates, offs)
        buf = resize!(bufs[t], length(mates))
        adaptive_sire!(buf, works[t], s, mates, sire, dam, D, κ)
        @inbounds for i in offs
            K[i] = 1.0 + 0.5 * buf[searchsortedfirst(mates, dam[i])]
        end
    end
    for b = 1:length(bounds)-1
        lo, hi = bounds[b], bounds[b+1] - 1
        groups = sire_groups(order, lo, hi, sire, dam)
        if threaded && length(groups) > 1
            Threads.@threads :static for t = 1:nt
                for gi = t:nt:length(groups)
                    run!(t, groups[gi]...)
                end
            end
        else
            for g in groups
                run!(1, g...)
            end
        end
        @inbounds for k = lo:hi
            i = order[k]
            s, d = sire[i], dam[i]
            D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))
        end
    end
    return K
end

adaptive(sire, dam; κ = 4.0) = inbreeding_adaptive(sire, dam; κ)
adaptive_t(sire, dam; κ = 4.0) = inbreeding_adaptive(sire, dam; κ, threaded = true)

# ---------------------------------------------------------------------------
# adaptive2: as adaptive, but both passes are chosen per sire from two O(N)
# precomputed quantities:
#   lomin[i]  the smallest index among i and its ancestors (exact);
#   na[i]     an estimate of the number of ancestors of i (itself included):
#             min(na[sire] + na[dam] + 1, i - lomin[i] + 1), exact without
#             overlap, otherwise capped by the index range.
# Backward: a heap trace (cost ~ κ a log a) or a contiguous scan of
# lomin[s]:s (cost ~ s - lomin[s]). Forward: Colleau over lo:hi (cost
# ~ hi - lo) or one heap trace per mate (cost ~ κ Σ_d na[d] log na[d]).

function ancestry_bounds(sire, dam)
    n = length(sire)
    lomin = collect(Int32, 1:n)
    na = ones(Float64, n)
    @inbounds for i = 1:n
        s, d = sire[i], dam[i]
        l = Int32(i); c = 1.0
        if s > 0; l = min(l, lomin[s]); c += na[s]; end
        if d > 0; l = min(l, lomin[d]); c += na[d]; end
        lomin[i] = l
        na[i] = min(c, Float64(i - l + 1))
    end
    return lomin, na
end

hcost(a, κ) = κ * a * log2(a + 2)

function adaptive2_sire!(out, wk::AWork, s, mates, sire, dam, D, κ, lomin, na)
    q, w, L, anc = wk.q, wk.w, wk.L, wk.anc
    # backward: q = L[s, :]
    if hcost(na[s], κ) < s - lomin[s] + 1
        trace!(q, wk, s, sire, dam)
        lo = Int(anc[end])
        scanned = false
    else
        q[s] = 1.0
        lo = Int(lomin[s])
        @inbounds for j = s:-1:lo
            qj = q[j]
            qj == 0.0 && continue
            p = sire[j]; p > 0 && (q[p] += 0.5qj)
            p = dam[j];  p > 0 && (q[p] += 0.5qj)
        end
        scanned = true
    end
    hi = mates[end]
    per_mate = 0.0
    @inbounds for d in mates
        per_mate += hcost(na[d], κ)
    end
    if hi - lo + 1 <= per_mate
        @inbounds for k = lo:hi
            uk = k <= s ? D[k] * q[k] : 0.0
            ps, pd = sire[k], dam[k]
            w[k] = uk + 0.5 * ((ps >= lo ? w[ps] : 0.0) + (pd >= lo ? w[pd] : 0.0))
        end
        @inbounds for (i, d) in enumerate(mates)
            out[i] = w[d]
        end
        fill!(view(w, lo:hi), 0.0)
    else
        @inbounds for (i, d) in enumerate(mates)
            anc_d = trace!(L, wk, d, sire, dam)
            acc = 0.0
            for j in anc_d
                acc += L[j] * D[j] * q[j]
                L[j] = 0.0
            end
            out[i] = acc
        end
    end
    fill!(view(q, lo:s), 0.0)
    return out
end

function inbreeding_adaptive2(sire, dam; κ = 4.0, threaded = false)
    n = length(sire)
    K = ones(n)
    D = zeros(n)
    lomin, na = ancestry_bounds(sire, dam)
    order, bounds = depth_blocks(sire, dam)
    nt = threaded ? Threads.nthreads() : 1
    works = [AWork(n) for _ = 1:nt]
    bufs = [Float64[] for _ = 1:nt]
    function run!(t, s, mates, offs)
        buf = resize!(bufs[t], length(mates))
        adaptive2_sire!(buf, works[t], s, mates, sire, dam, D, κ, lomin, na)
        @inbounds for i in offs
            K[i] = 1.0 + 0.5 * buf[searchsortedfirst(mates, dam[i])]
        end
    end
    for b = 1:length(bounds)-1
        lo, hi = bounds[b], bounds[b+1] - 1
        groups = sire_groups(order, lo, hi, sire, dam)
        if threaded && length(groups) > 1
            Threads.@threads :static for t = 1:nt
                for gi = t:nt:length(groups)
                    run!(t, groups[gi]...)
                end
            end
        else
            for g in groups
                run!(1, g...)
            end
        end
        @inbounds for k = lo:hi
            i = order[k]
            s, d = sire[i], dam[i]
            D[i] = 1.0 - 0.25 * ((s > 0 ? K[s] : 0.0) + (d > 0 ? K[d] : 0.0))
        end
    end
    return K
end

adaptive2(sire, dam; κ = 4.0) = inbreeding_adaptive2(sire, dam; κ)
adaptive2_t(sire, dam; κ = 4.0) = inbreeding_adaptive2(sire, dam; κ, threaded = true)
