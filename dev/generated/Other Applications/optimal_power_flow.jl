using SumOfSquares

import PowerModels
import PGLib
PowerModels.silence()

data = PGLib.pglib("pglib_opf_case14_ieee")
pm = PowerModels.instantiate_model(
    data,
    PowerModels.ACRPowerModel,
    PowerModels.build_opf,
)
model = pm.model

import Ipopt
set_optimizer(model, Ipopt.Optimizer)
set_silent(model)
optimize!(model)
upper_cost = objective_value(model)

import Clarabel
sdp_solver = optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
set_optimizer(
    model,
    () -> SumOfSquares.Optimizer(sdp_solver; sparsity = Sparsity.Variable()),
)
optimize!(model)
objective_bound(model)

upper_cost - objective_bound(model)

function solve_with_facial_reduction!(model; kws...)
    solver() = FacialReduction.Optimizer(sdp_solver)
    set_optimizer(model, () -> SumOfSquares.Optimizer(solver; kws...))
    optimize!(model)
    return unsafe_backend(model).relaxation
end

relaxation = solve_with_facial_reduction!(model; sparsity = Sparsity.Variable())
num_reductions = MOI.get(relaxation, FacialReduction.ReductionCount())

dual_status(relaxation; result = 2)

import MultivariatePolynomials as MP

function reduced_monomials(model, relaxation)
    attribute = SumOfSquares.MomentMatrixAttribute(result_index = 2)
    certificate = MOI.get(relaxation, attribute, relaxation[:certificate])
    polynomial_variables = unsafe_backend(model).model.variables
    names = Dict(
        polynomial_variables[optimizer_index(v)] => name(v) for
        v in all_variables(model)
    )
    return sort([
        names[only(MP.effective_variables(monomial))] for
        block in certificate.blocks for
        (i, monomial) in enumerate(block.basis) if !iszero(block.Q[i, i])
    ])
end

reduced = reduced_monomials(model, relaxation)

objective_function(model)

pg = PowerModels.var(pm, :pg, 1)
lower_bound(pg), upper_bound(pg)

num_multipliers(relaxation) =
    length(lagrangian_multipliers(relaxation[:certificate]))
putinar_multipliers = num_multipliers(relaxation)

relaxation = solve_with_facial_reduction!(
    model;
    sparsity = Sparsity.Variable(),
    certificate = Certificate.IntervalProducts,
)
num_reductions = MOI.get(relaxation, FacialReduction.ReductionCount())

interval_multipliers = num_multipliers(relaxation)
putinar_multipliers, interval_multipliers, objective_bound(model)

vr = PowerModels.var(pm, :vr, 1)
lower_bound(vr), upper_bound(vr)

for key in (:vr, :vi, :p, :q), v in values(PowerModels.var(pm, key))
    delete_lower_bound(v)
    delete_upper_bound(v)
end

relaxation = solve_with_facial_reduction!(
    model;
    sparsity = Sparsity.Variable(),
    certificate = Certificate.IntervalProducts,
)
num_reductions = MOI.get(relaxation, FacialReduction.ReductionCount())

final_multipliers = num_multipliers(relaxation)
final_multipliers, objective_bound(model)

block_sizes(relaxation) =
    [length(b.basis) for b in gram_matrix(relaxation[:certificate]).blocks]
maximum(block_sizes(relaxation))

relaxation = solve_with_facial_reduction!(
    model;
    sparsity = Sparsity.VariableMonomial(),
    certificate = Certificate.IntervalProducts,
)
maximum(block_sizes(relaxation)), objective_bound(model)

gap = 100 * (upper_cost - objective_bound(model)) / upper_cost
gap

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
