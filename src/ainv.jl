"""
    ainv(ped; verbose::Bool = false) -> SparseMatrixCSC{Float64, Int32}
    Ainv(ped; verbose::Bool = false) -> SparseMatrixCSC{Float64, Int32}

Compute the sparse inverse of the numerator relationship matrix (\$A^{-1}\$) directly from pedigree data using Henderson's (1976) rules.

`Ainv` is provided as an alias for `ainv`.

# Pedigree Preparation
`ped` is any Tables.jl table (a `DataFrame`, a `NamedTuple` of vectors, …) following these conventions:
1. **Required columns**: Must contain `:sire` and `:dam` (symbols or strings).
2. **Implicit individual IDs**: Row number `i` (`1 <= i <= nrow(ped)`) defines the ID of individual `i`. An explicit ID column is not required.
3. **Missing/Unknown parents**: Unknown parents **must be coded as `0`** (do not use `missing` or `nothing`).
4. **Ordering**: Parents must precede offspring in the rows (`sire < i` and `dam < i`).
   - If your raw dataset uses non-numeric or alphanumeric IDs, or is not sorted, recode it with [`renumber`](@ref): `renumber(ped)` on a table with columns `id`, `sire` and `dam` numbers the animals `1:N`, parents first, and carries the other columns along.
   - Run [`validate_pedigree`](@ref) to confirm that your pedigree conforms to these rules.

# Arguments
- `ped`: Pedigree table with `:sire` and `:dam` columns meeting the requirements above.
- `verbose::Bool`: If `true`, logs progress with `@info` at every 10% (default: `false`).

# Returns
- `SparseMatrixCSC{Float64, Int32}`: An \$N \\times N\$ sparse symmetric matrix representing \$A^{-1}\$.

# Examples
```jldoctest
using DataFrames, RelationshipMatrices

# Prepare a pedigree for 4 individuals:
# Animals 1 and 2 are base founders (parents unknown = 0).
# Animal 3 is offspring of sire 1 and dam 2.
# Animal 4 is offspring of sire 1 and dam 3.
ped = DataFrame(
    sire = [0, 0, 1, 1],
    dam  = [0, 0, 2, 3]
)

# Calculate sparse A-inverse
A_inv = ainv(ped)

# The uppercase alias produces the identical result
A_inv_alias = Ainv(ped)
A_inv == A_inv_alias

# Convert to dense matrix for inspection if desired:
Matrix(A_inv)
# output
4×4 Matrix{Float64}:
  2.0   0.5  -0.5  -1.0
  0.5   1.5  -1.0   0.0
 -0.5  -1.0   2.5  -1.0
 -1.0   0.0  -1.0   2.0
```
"""
function ainv(ped; verbose::Bool = false)
    validate_pedigree(ped)
    return _ainv(ped, verbose)
end

# Stable insertion sort on paired arrays (r[lo:hi], v[lo:hi]) by key r.
@inline function _insort_col!(r::Vector{Int32}, v::Vector{Float64}, lo::Int, hi::Int)
    @inbounds for i = (lo + 1):hi
        rk = r[i]
        vk = v[i]
        j = i - 1
        while j >= lo && r[j] > rk
            r[j + 1] = r[j]
            v[j + 1] = v[j]
            j -= 1
        end
        r[j + 1] = rk
        v[j + 1] = vk
    end
    return nothing
end

# Stable top-down merge sort on paired arrays (r[lo:hi], v[lo:hi]) by key r,
# using scratch buffers (tr, tv) of length >= hi - lo + 1.
function _msort_col!(
    r::Vector{Int32}, v::Vector{Float64},
    tr::Vector{Int32}, tv::Vector{Float64},
    lo::Int, hi::Int,
)
    if hi - lo <= 32
        _insort_col!(r, v, lo, hi)
        return nothing
    end
    mid = (lo + hi) >>> 1
    _msort_col!(r, v, tr, tv, lo, mid)
    _msort_col!(r, v, tr, tv, mid + 1, hi)
    @inbounds if r[mid] <= r[mid + 1]
        return nothing
    end
    nleft = mid - lo + 1
    @inbounds for k = 1:nleft
        tr[k] = r[lo + k - 1]
        tv[k] = v[lo + k - 1]
    end
    i, j, out = 1, mid + 1, lo
    @inbounds while i <= nleft && j <= hi
        if tr[i] <= r[j]
            r[out] = tr[i]
            v[out] = tv[i]
            i += 1
        else
            r[out] = r[j]
            v[out] = v[j]
            j += 1
        end
        out += 1
    end
    @inbounds while i <= nleft
        r[out] = tr[i]
        v[out] = tv[i]
        i += 1
        out += 1
    end
    return nothing
end

# `ainv` on a pedigree the caller has already validated.
# Direct 3-pass CSC assembly (no COO triplets, no `sparse(I, J, V)`):
#   Pass 1: count off-diagonal entries per column (+1 for the diagonal).
#   Pass 2: accumulate diagonals in-order and scatter off-diagonals into CSC slots.
#   Pass 3: stably sort each column by row index, merge duplicate (s, d) entries
#           in ascending animal order, and compact in-place.
function _ainv(ped, verbose::Bool)
    nid = _nrows(ped)
    nid == 0 && return spzeros(Float64, Int32, 0, 0)
    sire = _column(ped, :sire)
    dam = _column(ped, :dam)
    max_parent = 0
    @inbounds for i = 1:nid
        s = Int(sire[i])
        d = Int(dam[i])
        s > max_parent && (max_parent = s)
        d > max_parent && (max_parent = d)
    end
    jmax = max_parent + 1 # typically K of the last generation are not needed
    if verbose
        @info "Calculating A inverse of $(nid) individuals"
    end
    iid = max(1, nid ÷ 10)
    K = zeros(Float64, nid)
    copyto!(view(K, 1:jmax), _nrm_diag(ped, jmax))

    # Pass 1: exact upper-bound column counts (1 diagonal + off-diagonal contributions).
    # Use Int64 prefix sum to guard against intermediate overflow before Int32 cast.
    counts = ones(Int32, nid)
    @inbounds for i = 1:nid
        s = Int(sire[i])
        d = Int(dam[i])
        if s > 0
            counts[s] += Int32(1)
            counts[i] += Int32(1)
        end
        if d > 0
            counts[d] += Int32(1)
            counts[i] += Int32(1)
        end
        if s > 0 && d > 0 && s != d
            counts[d] += Int32(1)
            counts[s] += Int32(1)
        end
    end

    colptr = Vector{Int32}(undef, nid + 1)
    acc = Int64(1)
    @inbounds for j = 1:nid
        colptr[j] = Int32(acc)
        acc += Int64(counts[j])
    end
    colptr[nid + 1] = Int32(acc)
    nnz_raw = Int(acc - 1)

    rowval = Vector{Int32}(undef, nnz_raw)
    nzval = Vector{Float64}(undef, nnz_raw)
    # Slot colptr[j] holds the diagonal (j, j); off-diagonals start at colptr[j] + 1.
    cursor = Vector{Int32}(undef, nid)
    @inbounds for j = 1:nid
        cursor[j] = colptr[j] + Int32(1)
    end
    diag_val = zeros(Float64, nid)

    # Pass 2: Henderson's rules scattered directly into column slots.
    @inbounds for i = 1:nid
        if verbose && i % iid == 0
            @info "A inverse: $(round(Int, i / nid * 100))%"
        end
        s = Int(sire[i])
        d = Int(dam[i])
        x = 1.0
        if s > 0
            x -= 0.25 * K[s]
        end
        if d > 0
            x -= 0.25 * K[d]
        end
        alpha = 1.0 / x
        half_a = -0.5 * alpha
        qtr_a = 0.25 * alpha
        i32 = Int32(i)

        diag_val[i] += alpha

        if s > 0
            s32 = Int32(s)
            p = cursor[s]; rowval[p] = i32; nzval[p] = half_a; cursor[s] = p + Int32(1)
            p = cursor[i]; rowval[p] = s32; nzval[p] = half_a; cursor[i] = p + Int32(1)
            diag_val[s] += qtr_a
        end

        if d > 0
            d32 = Int32(d)
            p = cursor[d]; rowval[p] = i32; nzval[p] = half_a; cursor[d] = p + Int32(1)
            p = cursor[i]; rowval[p] = d32; nzval[p] = half_a; cursor[i] = p + Int32(1)
            diag_val[d] += qtr_a
        end

        if s > 0 && d > 0
            if s == d
                diag_val[s] += qtr_a
                diag_val[s] += qtr_a
            else
                s32 = Int32(s)
                d32 = Int32(d)
                p = cursor[d]; rowval[p] = s32; nzval[p] = qtr_a; cursor[d] = p + Int32(1)
                p = cursor[s]; rowval[p] = d32; nzval[p] = qtr_a; cursor[s] = p + Int32(1)
            end
        end
    end

    @inbounds for j = 1:nid
        p = colptr[j]
        rowval[p] = Int32(j)
        nzval[p] = diag_val[j]
    end

    # Pass 3: stably sort each column by row index, sum duplicates, compact in-place.
    tr = Int32[]
    tv = Float64[]
    write_pos = Int32(1)
    @inbounds for j = 1:nid
        p1 = Int(colptr[j])
        p2 = Int(colptr[j + 1]) - 1
        colptr[j] = write_pos
        len = p2 - p1 + 1
        if len > 1
            if len <= 32
                _insort_col!(rowval, nzval, p1, p2)
            else
                need = (len + 1) >>> 1
                if length(tr) < need
                    resize!(tr, need)
                    resize!(tv, need)
                end
                _msort_col!(rowval, nzval, tr, tv, p1, p2)
            end
        end
        r_prev = rowval[p1]
        v_acc = nzval[p1]
        for p = (p1 + 1):p2
            r_cur = rowval[p]
            if r_cur == r_prev
                v_acc += nzval[p]
            else
                rowval[write_pos] = r_prev
                nzval[write_pos] = v_acc
                write_pos += Int32(1)
                r_prev = r_cur
                v_acc = nzval[p]
            end
        end
        rowval[write_pos] = r_prev
        nzval[write_pos] = v_acc
        write_pos += Int32(1)
    end
    colptr[nid + 1] = write_pos
    nnz = Int(write_pos) - 1
    resize!(rowval, nnz)
    resize!(nzval, nnz)

    return SparseMatrixCSC{Float64, Int32}(nid, nid, colptr, rowval, nzval)
end

"""
    Ainv(ped; verbose::Bool = false)

Standard uppercase alias for [`ainv`](@ref).
"""
const Ainv = ainv
