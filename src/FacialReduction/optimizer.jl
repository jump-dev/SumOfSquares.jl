"""
    FacialReduction.Optimizer(solver; search_solver=solver,
                             search_cones=(DD, SDD), max_reductions=typemax(Int))

Wrap an SDP optimizer factory. Before the final solve, try the ordered
[`FacialReduction.SearchCones`](@ref) at each face until one yields a verified
exposing vector. Use `search_solver` to supply a separate optimizer supporting
the selected cones. Configure inner optimizers using
`optimizer_with_attributes`. Supports real affine SDPs in MOI triangle
coordinates, equalities and orthants, with standard MOI bridges for other
representations.

The final solve's results come first. A successful reduction appends one
dual `MOI.REDUCTION_CERTIFICATE` in the original coordinates. It exposes
the deepest prefix of the reduction sequence for which recovery succeeds.
Query [`FacialReduction.ReducedFace`](@ref) for the composed face.
If reverse dual recovery fails, the primal is available with dual status
`NO_SOLUTION`.
"""
mutable struct Optimizer <: MOI.AbstractOptimizer
    solver::Any
    search_solver::Any
    cones::Tuple{Vararg{DataType}}
    limit::Int
    silent::Bool
    cache::MOI.Utilities.Model{Float64}
    final::Union{Nothing,JuMP.Model}
    vars::Dict{MOI.VariableIndex,JuMP.VariableRef}
    blocks::Dict{MOI.ConstraintIndex,Block}
    duals::Vector{Union{Nothing,Vector{Float64}}}
    certificate::Vector{Float64}
    count::Int
    time::Float64
end

function Optimizer(
    solver;
    search_solver = solver,
    search_cones = (DD, SDD),
    max_reductions = typemax(Int),
)
    opt = Optimizer(
        solver,
        search_solver,
        (),
        0,
        false,
        MOI.Utilities.Model{Float64}(),
        nothing,
        Dict(),
        Dict(),
        [],
        [],
        0,
        0.0,
    )
    MOI.set(opt, SearchCones(), search_cones)
    MOI.set(opt, MaxReductions(), max_reductions)
    return opt
end

function _model(factory, silent)
    m = JuMP.Model(factory)
    JuMP.set_string_names_on_creation(m, false)
    if silent
        JuMP.set_silent(m)
    end
    return m
end

MOI.get(::Optimizer, ::MOI.SolverName) = "Permenter-Parrilo facial reduction"
MOI.supports(::Optimizer, ::Union{MOI.Silent,MaxReductions,SearchCones}) = true
MOI.get(opt::Optimizer, ::MOI.Silent) = opt.silent
function MOI.set(opt::Optimizer, ::MOI.Silent, silent::Bool)
    opt.silent = silent
    return
end
MOI.get(opt::Optimizer, ::SearchCones) = opt.cones
function MOI.set(opt::Optimizer, ::SearchCones, value)
    cones = value isa Tuple ? value : (value,)
    if isempty(cones) || !all(c -> c in (DD, SDD, PSD), cones)
        throw(
            ArgumentError(
                "search_cones requires DD, SDD or PSD triangle cone types",
            ),
        )
    end
    opt.cones = cones
    return
end
MOI.get(opt::Optimizer, ::MaxReductions) = opt.limit
function MOI.set(opt::Optimizer, ::MaxReductions, k::Integer)
    if k < 0
        throw(ArgumentError("max_reductions must be nonnegative"))
    end
    opt.limit = k
    return
end
MOI.supports_constraint(::Optimizer, ::Type{<:VF}, ::Type{<:Cone}) = true
MOI.supports(::Optimizer, ::MOI.ObjectiveFunction{F}) where {F<:SF} = true
MOI.supports(::Optimizer, ::MOI.ObjectiveSense) = true
MOI.is_valid(opt::Optimizer, i::MOI.Index) = MOI.is_valid(opt.cache, i)
MOI.is_empty(opt::Optimizer) = MOI.is_empty(opt.cache) && isnothing(opt.final)
function _clear!(opt)
    opt.final = nothing
    empty!(opt.vars)
    empty!(opt.blocks)
    empty!(opt.certificate)
    empty!(opt.duals)
    opt.count = 0
    opt.time = 0
    return
end
function MOI.empty!(opt::Optimizer)
    _clear!(opt)
    MOI.empty!(opt.cache)
    return
end
function MOI.copy_to(opt::Optimizer, src::MOI.ModelLike)
    MOI.empty!(opt)
    for (F, S) in MOI.get(src, MOI.ListOfConstraintTypesPresent())
        if !MOI.supports_constraint(opt, F, S)
            throw(MOI.UnsupportedConstraint{F,S}())
        end
    end
    return MOI.copy_to(opt.cache, src)
end
function MOI.get(
    opt::Optimizer,
    a::Union{MOI.ConstraintFunction,MOI.ConstraintSet},
    ci::MOI.ConstraintIndex,
)
    return MOI.get(opt.cache, a, ci)
end
function MOI.get(
    opt::Optimizer,
    a::Union{
        MOI.ObjectiveSense,
        MOI.ObjectiveFunctionType,
        MOI.ObjectiveFunction,
    },
)
    return MOI.get(opt.cache, a)
end

function MOI.get(
    opt::Optimizer,
    attr::Union{
        MOI.NumberOfVariables,
        MOI.ListOfVariableIndices,
        MOI.NumberOfConstraints,
        MOI.ListOfConstraintIndices,
        MOI.ListOfConstraintTypesPresent,
        MOI.ListOfModelAttributesSet,
        MOI.ListOfConstraintAttributesSet,
        MOI.ListOfVariableAttributesSet,
    },
)
    return MOI.get(opt.cache, attr)
end

function _affine(F, x)
    f = _linear(F[:, 2:end], x)
    for i in eachindex(f)
        JuMP.add_to_expression!(f[i], Float64(F[i, 1]))
    end
    return f
end

function _weights(b)
    return b.set isa PSD ?
           [i == j ? 1 : 2 for j in axes(b.basis, 1) for i in 1:j] :
           ones(Int, length(b.rows))
end

function _solve!(opt)
    vars = MOI.get(opt.cache, MOI.ListOfVariableIndices())
    blocks, F = _data(opt.cache, vars)
    steps = Step[]
    while length(steps) < opt.limit
        found = _search(opt, blocks, F)
        if isnothing(found)
            break
        end
        y, kernels = found
        push!(steps, Step(_embedding.(blocks), y))
        for (b, (free, N)) in zip(blocks, kernels)
            b.reps = b.reps[free]
            b.basis = b.basis * N
        end
    end
    m = _model(opt.solver, opt.silent)
    x = JuMP.@variable(m, [1:length(vars)])
    opt.vars = Dict(zip(vars, x))
    sense = MOI.get(opt.cache, MOI.ObjectiveSense())
    if sense != MOI.FEASIBILITY_SENSE
        obj_type = MOI.get(opt.cache, MOI.ObjectiveFunctionType())
        of = MOI.get(opt.cache, MOI.ObjectiveFunction{obj_type}())
        f = convert(MOI.ScalarAffineFunction{Float64}, of)
        obj = JuMP.AffExpr(f.constant)
        for t in f.terms
            JuMP.add_to_expression!(obj, t.coefficient, opt.vars[t.variable])
        end
        JuMP.set_objective(m, sense, obj)
    end
    maps = _maps.(blocks)
    retained = Dict{MOI.ConstraintIndex,JuMP.ConstraintRef}()
    for (b, (keep, _)) in zip(blocks, maps)
        opt.blocks[b.index] = b
        if !isempty(keep)
            cone =
                b.set isa PSD ? PSD(length(b.reps)) :
                MOI.Nonnegatives(length(keep))
            retained[b.index] =
                JuMP.@constraint(m, _affine(F[b.rows[keep], :], x) in cone)
        end
    end
    E = isempty(blocks) ? SP.spzeros(Int, 0, 0) : SP.blockdiag(last.(maps)...)
    H = E*F
    # Removing dependent face equations is important for SDP solvers. Keep
    # the constant column so an inconsistent affine slice stays inconsistent.
    independent, _ = _eliminate(SP.sparse(H'))
    E = E[independent, :]
    eq = JuMP.@constraint(m, _affine(H[independent, :], x) .== 0)
    JuMP.optimize!(m)
    opt.final = m
    opt.count = length(steps)
    if !isempty(steps)
        opt.certificate = Float64.(_certificate(steps, blocks))
    end
    affine_data = Float64.(F)
    for i in 1:JuMP.result_count(m)
        if JuMP.dual_status(m; result = i) == MOI.NO_SOLUTION
            push!(opt.duals, nothing)
            continue
        end
        y = Float64.(E)' * Float64[JuMP.dual(c; result = i) for c in eq]
        for (b, (keep, _)) in zip(blocks, maps)
            if !isempty(keep)
                d = JuMP.dual(retained[b.index]; result = i)
                y[b.rows[keep]] .+= _weights(b)[keep] .* d
            end
        end
        push!(opt.duals, _lift(y, steps, blocks, affine_data))
    end
    return
end

function MOI.optimize!(opt::Optimizer)
    _clear!(opt)
    opt.time = @elapsed _solve!(opt)
    return
end

MOI.get(opt::Optimizer, ::ReductionCount) = opt.count
function MOI.get(opt::Optimizer, ::ReducedFace, ci::MOI.ConstraintIndex)
    return copy(_embedding(opt.blocks[ci]))
end
MOI.get(opt::Optimizer, ::MOI.SolveTimeSec) = opt.time
function MOI.get(opt::Optimizer, ::MOI.TerminationStatus)
    return isnothing(opt.final) ? MOI.OPTIMIZE_NOT_CALLED :
           JuMP.termination_status(opt.final)
end
function MOI.get(opt::Optimizer, ::MOI.RawStatusString)
    return isnothing(opt.final) ? "optimize! not called" :
           JuMP.raw_status(opt.final)
end
function MOI.get(opt::Optimizer, ::MOI.ResultCount)
    return length(opt.duals) + !isempty(opt.certificate)
end
function MOI.get(opt::Optimizer, a::MOI.PrimalStatus)
    if 1 <= a.result_index <= length(opt.duals)
        return JuMP.primal_status(opt.final; result = a.result_index)
    end
    return MOI.NO_SOLUTION
end
function MOI.get(opt::Optimizer, a::MOI.DualStatus)
    i = a.result_index
    if !isempty(opt.certificate) && i == length(opt.duals)+1
        return MOI.REDUCTION_CERTIFICATE
    elseif 1 <= i <= length(opt.duals) && !isnothing(opt.duals[i])
        return JuMP.dual_status(opt.final; result = i)
    end
    return MOI.NO_SOLUTION
end
function MOI.get(opt::Optimizer, a::MOI.VariablePrimal, vi::MOI.VariableIndex)
    MOI.check_result_index_bounds(opt, a)
    if MOI.get(opt, MOI.PrimalStatus(a.result_index)) == MOI.NO_SOLUTION
        throw(MOI.GetAttributeNotAllowed(a, "No primal result"))
    end
    return JuMP.value(opt.vars[vi]; result = a.result_index)
end
function MOI.get(
    opt::Optimizer,
    a::MOI.ConstraintPrimal,
    ci::MOI.ConstraintIndex,
)
    MOI.check_result_index_bounds(opt, a)
    return MOI.Utilities.get_fallback(opt, a, ci)
end
function MOI.get(opt::Optimizer, a::MOI.ConstraintDual, ci::MOI.ConstraintIndex)
    MOI.check_result_index_bounds(opt, a)
    b = opt.blocks[ci]
    if a.result_index > length(opt.duals)
        y = opt.certificate
    else
        y = opt.duals[a.result_index]
        if isnothing(y)
            throw(
                MOI.GetAttributeNotAllowed(
                    a,
                    "No recovered dual in the original cone",
                ),
            )
        end
    end
    return y[b.rows] ./ _weights(b)
end
function MOI.get(opt::Optimizer, a::MOI.ObjectiveValue)
    MOI.check_result_index_bounds(opt, a)
    if MOI.get(opt, MOI.PrimalStatus(a.result_index)) == MOI.NO_SOLUTION
        throw(MOI.GetAttributeNotAllowed(a, "No primal result"))
    end
    return JuMP.objective_value(opt.final; result = a.result_index)
end
function MOI.get(opt::Optimizer, a::MOI.DualObjectiveValue)
    MOI.check_result_index_bounds(opt, a)
    status = MOI.get(opt, MOI.DualStatus(a.result_index))
    if status == MOI.REDUCTION_CERTIFICATE
        return 0.0
    elseif status == MOI.NO_SOLUTION
        throw(
            MOI.GetAttributeNotAllowed(
                a,
                "No recovered dual in the original cone",
            ),
        )
    end
    return JuMP.dual_objective_value(opt.final; result = a.result_index)
end
MOI.get(opt::Optimizer, ::MOI.ObjectiveBound) = JuMP.objective_bound(opt.final)
