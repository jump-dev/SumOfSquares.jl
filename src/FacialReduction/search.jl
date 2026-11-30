struct Atom
    block::Int
    i::Int
    j::Int # zero for a coordinate atom
    sign::Int
end

# Columns are covectors for the ordinary dot product on packed entries.
# In particular vv' puts twice its off-diagonal entry in such a column.
function _directions(blocks, n)
    I, J, V = Int[], Int[], Int[]
    atoms = Atom[]
    function entry(i, j, v)
        push!(I, i)
        push!(J, j)
        push!(V, v)
        return
    end
    for (k, b) in enumerate(blocks)
        reps = _reps(b)
        for (h, j) in enumerate(reps)
            push!(atoms, Atom(k, j, 0, 0))
            d = b.set isa PSD ? _triangle(j, j) : j
            entry(b.rows[d], length(atoms), 1)
            if b.set isa PSD
                for i in @view(reps[1:(h-1)]), s in (-1, 1)
                    push!(atoms, Atom(k, i, j, s))
                    col = length(atoms)
                    entry(b.rows[_triangle(i, i)], col, 1)
                    entry(b.rows[_triangle(j, j)], col, 1)
                    entry(b.rows[_triangle(i, j)], col, 2s)
                end
            end
        end
    end
    cols = length(atoms)
    for b in blocks
        _, E = _maps(b)
        rows, inds, vals = SP.findnz(E)
        for (r, i, v) in zip(rows, inds, vals)
            entry(b.rows[i], cols+r, v)
        end
        cols += size(E, 1)
    end
    return atoms, SP.sparse(I, J, V, n, cols)
end

function _linear(A, x)
    f = [JuMP.AffExpr(0.0) for _ in axes(A, 1)]
    for j in axes(A, 2), p in SP.nzrange(A, j)
        JuMP.add_to_expression!(
            f[SP.rowvals(A)[p]],
            Float64(SP.nonzeros(A)[p]),
            x[j],
        )
    end
    return f
end

function _search(opt, blocks, F)
    atoms, D = _directions(blocks, size(F, 1))
    n = length(atoms)
    if iszero(n)
        return nothing
    end
    K = F' * D
    lp = _model(opt.search_solver, opt.silent)
    t = JuMP.@variable(lp, [1:size(D, 2)])
    # Homogeneity lets each attainable positive coefficient reach one.
    # The bounded auxiliaries therefore maximize support in a single LP.
    h = JuMP.@variable(lp, [1:n], lower_bound = 0, upper_bound = 1)
    JuMP.@constraint(lp, t[1:n] .>= h)
    JuMP.@constraint(lp, _linear(K, t) .== 0)
    JuMP.@objective(lp, Max, sum(h))
    JuMP.optimize!(lp)
    if !JuMP.is_solved_and_feasible(lp; allow_almost = true)
        return nothing
    end
    positive = findall(>(0.5), JuMP.value.(h))
    if isempty(positive)
        return nothing
    end
    keep = vcat(positive, (n+1):size(D, 2))
    weights = JuMP.value.(t[keep])
    if !all(isfinite, weights)
        return nothing
    end
    # A small residual alone can incorrectly cut off strictly feasible
    # slices. Reconstruct a null vector for the exact input coefficients.
    _, exact = _eliminate(K[:, keep], Q.(weights))
    selected = exact[eachindex(positive)]
    if any(<(0), selected) || all(iszero, selected)
        return nothing
    end
    y = D[:, keep] * exact
    y ./= maximum(abs, y)
    return y, atoms[positive[findall(>(0), selected)]]
end
