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

# Lift a reduced cone multiplier and the free multipliers of the face
# equations to the original packed covector. Off-diagonals count twice
# in the trace pairing.
function _dual_map(b)
    keep, E = _maps(b)
    d = length(keep)
    injection = SP.sparse(keep, 1:d, _weights(b)[keep], length(b.rows), d)
    return hcat(injection, E')
end

function _face_kernel(b, y, cone)
    W = _compress(b, b.basis, y)
    n = length(b.reps)
    if !(b.set isa PSD)
        if any(<(0), W)
            return nothing
        end
        free = findall(iszero, W)
        return free, _identity(n)[:, free]
    end
    if cone === DD
        if any(i -> 2W[i, i] < sum(abs, view(W, i, :)), axes(W, 1))
            return nothing
        end
    elseif cone === SDD
        # A symmetric matrix is SDD iff its comparison matrix is PSD:
        # on each irreducible component the latter has a positive
        # eigenvector for its smallest eigenvalue, giving the scaling.
        comparison = -abs.(W)
        for i in axes(W, 1)
            comparison[i, i] = W[i, i]
        end
        if isnothing(_psd_echelon(comparison))
            return nothing
        end
    end
    echelon = _psd_echelon(W)
    return isnothing(echelon) ? nothing : _kernel(echelon)
end

function _verified_direction(values, K, D, blocks, cone, measure, previous)
    if !all(isfinite, values)
        return nothing
    end
    # Project reconstructed coefficients onto the exact nullspace. Coarse
    # rationalization can recover a singular witness despite solver noise.
    for tol in (1e-6, 1e-4, 1e-9, 0.0)
        coeff = rationalize.(BigInt, values; tol)
        _, exact = _eliminate(K, coeff)
        if LA.dot(measure, exact) <= 0
            continue
        end
        y = D * exact
        kernels = [_face_kernel(b, y, cone) for b in blocks]
        if any(isnothing, kernels)
            continue
        end
        y ./= maximum(abs, y)
        if !isnothing(previous)
            y .+= first(previous)
            kernels = [_face_kernel(b, y, cone) for b in blocks]
            y ./= maximum(abs, y)
        end
        return y, kernels
    end
    return nothing
end

# The trace on the kernel of the accumulated witness is positive iff
# adding the new PSD witness strictly increases its rank. This works
# with an extreme-point LP solver as well as an interior-point solver.
function _trace_measure(blocks, maps, kernels)
    measure = Q[]
    for (i, (b, map)) in enumerate(zip(blocks, maps))
        n = length(b.reps)
        N = isnothing(kernels) ? _identity(n) : last(kernels[i])
        if b.set isa PSD
            G = N * N'
            entries = [(j == k ? 1 : 2) * G[j, k] for k in 1:n for j in 1:k]
        else
            entries = vec(sum(N; dims = 2))
        end
        append!(measure, entries)
        append!(measure, zeros(Q, size(map, 2)-length(entries)))
    end
    return measure
end

function _search_cone(opt, cone, blocks, maps, K, D)
    model = _model(opt.search_solver, opt.silent)
    SOS._add_matrix_cone_bridges(model)
    t = JuMP.VariableRef[]
    for (b, map) in zip(blocks, maps)
        n = length(b.reps)
        dim = 0
        if n > 0
            set = if !(b.set isa PSD)
                MOI.Nonnegatives(n)
            elseif cone === PSD
                PSD(n)
            else
                SOS.matrix_cone(cone, n)
            end
            dim = MOI.dimension(set)
            append!(t, JuMP.@variable(model, [1:dim] in set))
        end
        append!(t, JuMP.@variable(model, [1:(size(map, 2)-dim)]))
    end
    # Every nonzero PSD/orthant witness can be scaled to have unit trace.
    measure = _trace_measure(blocks, maps, nothing)
    JuMP.@constraint(model, LA.dot(Float64.(measure), t) == 1)
    JuMP.@constraint(model, _linear(K, t) .== 0)
    previous = nothing
    while true
        JuMP.optimize!(model)
        if !JuMP.is_solved_and_feasible(model; allow_almost = true)
            return previous
        end
        found = _verified_direction(
            JuMP.value.(t),
            K,
            D,
            blocks,
            cone,
            measure,
            previous,
        )
        if isnothing(found)
            return previous
        end
        previous = found
        measure = _trace_measure(blocks, maps, last(found))
        if iszero(measure)
            return found
        end
        coeff = Float64.(measure ./ maximum(abs, measure))
        JuMP.@objective(model, Max, LA.dot(coeff, t))
    end
end

function _search(opt, blocks, F)
    if all(b -> isempty(b.reps), blocks)
        return nothing
    end
    maps = _dual_map.(blocks)
    D = SP.blockdiag(maps...)
    K = F' * D
    for cone in opt.cones
        found = _search_cone(opt, cone, blocks, maps, K, D)
        if !isnothing(found)
            return found
        end
    end
    return nothing
end
