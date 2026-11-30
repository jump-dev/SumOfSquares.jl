# A face is parametrized by X = U Z U'. The representative rows of U
# form an identity matrix, so Z is a principal submatrix of X.
mutable struct Block
    index::MOI.ConstraintIndex
    set::Cone
    rows::UnitRange{Int}
    reps::Vector{Int}
    basis::SP.SparseMatrixCSC{Q,Int}
end

_triangle(i, j) = MOI.Utilities.trimap(i, j)
_embedding(b) = b.basis

function _identity(n)
    return SP.sparse(1:n, 1:n, ones(Q, n), n, n)
end

# Keep the representative entries and impose E*X = 0 on the rest.
# E' then lifts the corresponding equality multipliers.
function _maps(b)
    n = length(b.rows)
    if !(b.set isa PSD)
        return b.reps, _identity(n)[setdiff(1:n, b.reps), :]
    end
    keep =
        [_triangle(b.reps[i], j) for (k, j) in enumerate(b.reps) for i in 1:k]
    drop = setdiff(1:n, keep)
    E = _identity(n)[drop, :]
    # Visit only the nonzeros of each pair of basis rows. Their symmetric
    # outer product gives the coefficients of (U Z U')[i,j] in packed Z.
    Ut = copy(transpose(b.basis))
    I, J, V = Int[], Int[], Q[]
    for (r, k) in enumerate(drop)
        i, j = MOI.Utilities.inverse_trimap(k)
        for p in SP.nzrange(Ut, i), q in SP.nzrange(Ut, j)
            u, v = SP.rowvals(Ut)[p], SP.rowvals(Ut)[q]
            push!(I, r)
            push!(J, keep[_triangle(u, v)])
            push!(V, SP.nonzeros(Ut)[p] * SP.nonzeros(Ut)[q])
        end
    end
    return keep, E - SP.sparse(I, J, V, length(drop), n)
end

function _data(model, vars)
    col = Dict(x => i + 1 for (i, x) in enumerate(vars))
    I, J, V = Int[], Int[], Q[]
    blocks = Block[]
    nrows = 0
    for (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
        for ci in MOI.get(model, MOI.ListOfConstraintIndices{F,S}())
            set = MOI.get(model, MOI.ConstraintSet(), ci)
            f = convert(
                MOI.VectorAffineFunction{Float64},
                MOI.get(model, MOI.ConstraintFunction(), ci),
            )
            rows = nrows .+ (1:length(f.constants))
            for (i, v) in enumerate(f.constants)
                if !iszero(v)
                    push!(I, rows[i])
                    push!(J, 1)
                    push!(V, v)
                end
            end
            for t in f.terms
                push!(I, rows[t.output_index])
                push!(J, col[t.scalar_term.variable])
                push!(V, t.scalar_term.coefficient)
            end
            n = set isa PSD ? set.side_dimension : length(rows)
            reps = set isa MOI.Zeros ? Int[] : collect(1:n)
            push!(blocks, Block(ci, set, rows, reps, _identity(n)[:, reps]))
            nrows += length(rows)
        end
    end
    return blocks, SP.sparse(I, J, V, nrows, length(vars) + 1)
end

# Sparse exact column elimination. The dependency for a free column has
# that column's coefficient equal to one and uses only earlier pivots.
function _eliminate(A, coefficients = nothing)
    basis = Dict{Int,Tuple{Dict{Int,Q},Dict{Int,Q}}}()
    pivots = Int[]
    x = zeros(Q, size(A, 2))
    for j in axes(A, 2)
        rows, vals = SP.findnz(A[:, j])
        v = Dict(i => Q(a) for (i, a) in zip(rows, vals) if !iszero(a))
        w = isnothing(coefficients) ? Dict{Int,Q}() : Dict(j => one(Q))
        while !isempty(v)
            i = minimum(keys(v))
            a = v[i]
            if !haskey(basis, i)
                for d in (v, w), k in keys(d)
                    d[k] /= a
                end
                basis[i] = (v, w)
                push!(pivots, j)
                break
            end
            for (d, p) in zip((v, w), basis[i]), (k, value) in p
                d[k] = get(d, k, zero(Q)) - a * value
                if iszero(d[k])
                    delete!(d, k)
                end
            end
        end
        if isempty(v) && !isnothing(coefficients)
            for (k, a) in w
                x[k] += a * coefficients[j]
            end
        end
    end
    return pivots, x
end
