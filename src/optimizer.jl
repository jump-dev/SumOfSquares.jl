"""
    Optimizer{T}(solver; sparsity = Sparsity.NoPattern())

Optimizer computing a bound on the objective value of a polynomial
optimization problem using its Lasserre / Sum-of-Squares relaxation, see
[`PolyJuMP.AbstractRelaxationOptimizer`](@ref) with the cone [`SOSCone`](@ref)
as certificate of nonnegativity.
The level of the hierarchy is chosen for each constraint with the
`PolyJuMP.MultiplierMaxdegree` constraint attribute.
The relaxation is solved with `solver` and the bound can be queried with
`MOI.ObjectiveBound()`.

Pass a `sparsity` pattern, such as `Sparsity.VariableMonomial()`, to build
the same sparse certificate as an SOS constraint on the polynomial domain.
The sparse relaxation returns an objective bound. Its block moment matrices
do not currently support extraction of primal solutions.

*Polynomial matrix inequalities* `G_k(x) ⪰ 0` are also supported with
[`SOSMatrixCone`](@ref) as certificate of positive semidefiniteness of their
multiplier [HL06], see [`PolyJuMP.matrix_nonnegativity_cone`](@ref). Such a
constraint is added by constraining a matrix of polynomial expressions to
`PSDCone()`; a [`SOSCone`](@ref) constraint whose coefficients are affine in
`x` is also reformulated into one by the Sum-of-Squares bridges, its Gram
matrix becoming `G_k`.

[HL06] Henrion, Didier and Lasserre, Jean-Bernard.
*Convergent relaxations of polynomial matrix inequalities and static output
feedback.*
IEEE Transactions on Automatic Control 51.2 (2006): 192-202.
"""
mutable struct Optimizer{T} <: PolyJuMP.AbstractRelaxationOptimizer{T}
    model::PolyJuMP.Model{T}
    multiplier_maxdegree::Dict{MOI.ConstraintIndex,Int}
    solver::Any
    sparsity::Sparsity.Pattern
    relaxation::Union{Nothing,JuMP.GenericModel{T}}
    solutions::Vector{PolyJuMP.Solution{T}}
    feasibility_tolerance::T
    solve_time::Float64
end

function Optimizer{T}(
    solver;
    sparsity::Sparsity.Pattern = Sparsity.NoPattern(),
    feasibility_tolerance = sqrt(Base.rtoldefault(T)),
) where {T}
    return Optimizer{T}(
        PolyJuMP.Model{T}(),
        Dict{MOI.ConstraintIndex,Int}(),
        solver,
        sparsity,
        nothing,
        PolyJuMP.Solution{T}[],
        feasibility_tolerance,
        NaN,
    )
end

Optimizer(solver; kws...) = Optimizer{Float64}(solver; kws...)

MOI.get(::Optimizer, ::MOI.SolverName) = "SumOfSquares"

PolyJuMP.nonnegativity_cone(::Optimizer) = SOSCone()

PolyJuMP.matrix_nonnegativity_cone(::Optimizer) = SOSMatrixCone()

# At a common truncation degree, keep the original polynomials together so
# the sparsity graph sees their supports before multipliers are introduced.
# A constraint with a different degree needs its own explicit multiplier.
function _sparse_lagrangian(model::Optimizer{T}, relaxation, f, t) where {T}
    pop = model.model
    x = MP.variables(pop)
    eqs = PolyJuMP._equalities(pop.set)
    ineqs = PolyJuMP._inequalities(pop.set)
    mats = pop.matrix_inequalities
    d = max(
        PolyJuMP.default_maxdegree(MP.monomials(f), pop.set),
        maximum(PolyJuMP._maxdegree, mats; init = 0),
    )
    d += isodd(d)
    eq_degrees = [d - MP.maxdegree(h) for h in eqs]
    ineq_degrees = [d - MP.maxdegree(g) for g in ineqs]
    mat_degrees = [d - PolyJuMP._maxdegree(G) for G in mats]
    maxdegree = d
    for (ci, degree) in model.multiplier_maxdegree
        degrees = if ci isa PolyJuMP._MatrixIndex
            mat_degrees
        elseif ci isa MOI.ConstraintIndex{<:Any,<:MOI.EqualTo}
            eq_degrees
        else
            ineq_degrees
        end
        # Each default multiplier times its generator has degree d.
        increase = degree - degrees[ci.value]
        maxdegree = max(maxdegree, d + increase)
        degrees[ci.value] = degree
    end
    maxdegree += isodd(maxdegree)
    lagrangian = pop.objective_sense == MOI.MAX_SENSE ? t - f : f - t
    for (G, degree) in zip(mats, mat_degrees)
        Σ = PolyJuMP._matrix_multiplier(relaxation, x, size(G, 1), degree)
        JuMP.@constraint(relaxation, Σ in SOSMatrixCone())
        lagrangian -= sum(G .* Σ)
    end
    equations = typeof(f)[]
    for (h, degree) in zip(eqs, eq_degrees)
        if degree == maxdegree - MP.maxdegree(h)
            push!(equations, h)
        else
            lagrangian -= PolyJuMP._multiplier(relaxation, x, degree) * h
        end
    end
    domain = if isempty(equations)
        FullSpace()
    else
        SemialgebraicSets.truncated(algebraic_set(equations), maxdegree)
    end
    inequalities = typeof(f)[]
    for (g, degree) in zip(ineqs, ineq_degrees)
        if degree == maxdegree - MP.maxdegree(g)
            push!(inequalities, g)
        else
            basis = MP.monomials(x, 0:fld(degree, 2))
            σ = JuMP.@variable(relaxation, variable_type = SOSPoly(basis))
            lagrangian -= MP.polynomial(σ) * g
        end
    end
    if !isempty(inequalities)
        domain = BasicSemialgebraicSet(domain, inequalities)
    end
    return lagrangian, domain, maxdegree
end

function PolyJuMP._optimize!(model::Optimizer{T}) where {T}
    if model.sparsity isa Sparsity.NoPattern
        return invoke(
            PolyJuMP._optimize!,
            Tuple{PolyJuMP.AbstractRelaxationOptimizer{T}},
            model,
        )
    end
    PolyJuMP._invalidate!(model)
    pop = model.model
    relaxation = JuMP.GenericModel{T}(model.solver)
    t = JuMP.@variable(relaxation)
    f =
        if pop.objective_sense == MOI.FEASIBILITY_SENSE ||
           isnothing(pop.objective_function)
            zero(PolyJuMP.PolyType{T})
        else
            pop.objective_function
        end
    p, domain, degree = _sparse_lagrangian(model, relaxation, f, t)
    JuMP.@constraint(
        relaxation,
        certificate,
        p in SOSCone(),
        domain = domain,
        maxdegree = degree,
        sparsity = model.sparsity
    )
    sense = pop.objective_sense == MOI.MAX_SENSE ? MOI.MIN_SENSE : MOI.MAX_SENSE
    JuMP.set_objective(relaxation, sense, t)
    JuMP.optimize!(relaxation)
    model.relaxation = relaxation
    return
end

"""
    PolyJuMP.recover_solutions(model::Optimizer, relaxation, cref, lagrangian)

Recover candidate solutions from the dual of the SOS constraint `cref` of the
Lagrangian. This dual is a moment matrix and, if the relaxation is tight and
the moments correspond to an atomic measure, the atoms of this measure are
optimal solutions [HL05]. The extraction of the atoms is implemented by
`MultivariateMoments.atomic_measure`; an empty vector of solutions is
returned when it detects that the moment matrix is not atomic.

[HL05] Henrion, Didier, and Jean-Bernard Lasserre.
"Detecting global optimality and extracting solutions in GloptiPoly."
Positive polynomials in control. Springer (2005): 293-310.
"""
function PolyJuMP.recover_solutions(
    model::Optimizer{T},
    relaxation::JuMP.GenericModel{T},
    cref::JuMP.ConstraintRef,
    lagrangian,
) where {T}
    solutions = PolyJuMP.Solution{T}[]
    if JuMP.termination_status(relaxation) != MOI.OPTIMAL
        return solutions
    end
    ν = MultivariateMoments.moment_matrix(cref)
    measure = MultivariateMoments.atomic_measure(ν, sqrt(Base.rtoldefault(T)))
    if isnothing(measure)
        return solutions
    end
    x = MP.variables(model.model)
    for atom in measure.atoms
        values = zeros(T, length(x))
        for (j, var) in enumerate(measure.variables)
            values[findfirst(isequal(var), x)] = atom.center[j]
        end
        push!(
            solutions,
            PolyJuMP.Solution(values, model.model, model.feasibility_tolerance),
        )
    end
    return solutions
end
