"""
    Optimizer{T}(solver; sparsity = Sparsity.NoPattern(), certificate = identity)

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

Pass a `certificate` as on an SOS constraint, or a function of its default
certificate. For example, `certificate = Certificate.IntervalProducts` pairs
opposing affine bounds before computing the multiplier bases. A function
receives the default certificate for the selected sparsity and degree.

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
    certificate::Any
    relaxation::Union{Nothing,JuMP.GenericModel{T}}
    solutions::Vector{PolyJuMP.Solution{T}}
    feasibility_tolerance::T
    solve_time::Float64
end

function Optimizer{T}(
    solver;
    sparsity::Sparsity.Pattern = Sparsity.NoPattern(),
    certificate = identity,
    feasibility_tolerance = sqrt(Base.rtoldefault(T)),
) where {T}
    return Optimizer{T}(
        PolyJuMP.Model{T}(),
        Dict{MOI.ConstraintIndex,Int}(),
        solver,
        sparsity,
        certificate,
        nothing,
        PolyJuMP.Solution{T}[],
        feasibility_tolerance,
        NaN,
    )
end

Optimizer(solver; kws...) = Optimizer{Float64}(solver; kws...)

MOI.get(::Optimizer, ::MOI.SolverName) = "SumOfSquares"

"""
    RelaxationCertificate()

Optimizer attribute selecting the certificate of the polynomial Lagrangian.
Accepts the same values as the `certificate` constructor keyword.
"""
struct RelaxationCertificate <: MOI.AbstractOptimizerAttribute end
MOI.supports(::Optimizer, ::RelaxationCertificate) = true
MOI.get(model::Optimizer, ::RelaxationCertificate) = model.certificate
function MOI.set(model::Optimizer, ::RelaxationCertificate, certificate)
    model.certificate = certificate
    PolyJuMP._invalidate!(model)
    return
end

PolyJuMP.nonnegativity_cone(::Optimizer) = SOSCone()

PolyJuMP.matrix_nonnegativity_cone(::Optimizer) = SOSMatrixCone()

# The domain is given to the SOS constraint so that its sparsity pattern
# takes the supports of the equalities and inequalities into account.
function PolyJuMP.nonnegativity_constraint(
    model::Optimizer,
    relaxation::JuMP.GenericModel,
    p,
    domain::AbstractSemialgebraicSet,
    maxdegree::Int,
)
    return JuMP.@constraint(
        relaxation,
        certificate,
        p in SOSCone(),
        domain = domain,
        maxdegree = maxdegree,
        sparsity = model.sparsity,
        certificate = model.certificate
    )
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
    # The moment matrices of a sparse certificate do not support the
    # extraction of atoms yet
    if JuMP.termination_status(relaxation) != MOI.OPTIMAL ||
       !(model.sparsity isa Sparsity.NoPattern)
        return solutions
    end
    ν = MultivariateMoments.moment_matrix(cref)
    if ν isa MultivariateMoments.BlockDiagonalMomentMatrix
        return solutions
    end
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
