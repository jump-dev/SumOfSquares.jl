# # Optimal Power Flow

#md # [![](https://mybinder.org/badge_logo.svg)](@__BINDER_ROOT_URL__/generated/Other Applications/optimal_power_flow.ipynb)
#md # [![](https://img.shields.io/badge/show-nbviewer-579ACA.svg)](@__NBVIEWER_ROOT_URL__/generated/Other Applications/optimal_power_flow.ipynb)
# **Contributed by**: Benoît Legat

# The Alternating Current Optimal Power Flow (AC-OPF) problem looks for the
# cheapest way to operate a power network subject to the physical laws governing
# the flow of electricity. It is nonconvex, so a local solver finds an operating
# point without telling how far it is from the cheapest one. In this tutorial,
# we give the JuMP model built by
# [PowerModels](https://github.com/lanl-ansi/PowerModels.jl) to
# `SumOfSquares.Optimizer` to get a lower bound on the cost. We then use
# facial reduction to find out what can be improved in the formulation.

using Test #src
using SumOfSquares

# ## Building the model with PowerModels
#
# We load a small instance of the [PGLib](https://github.com/power-grid-lib/pglib-opf)
# benchmark library. The default AC formulation of PowerModels uses polar
# voltages, so its constraints contain sines and cosines. With the rectangular
# voltages `vr + im * vi` of `ACRPowerModel`, all constraints are quadratic.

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

# Ipopt finds a feasible operating point. Its cost is an upper bound on the
# minimum.

import Ipopt
set_optimizer(model, Ipopt.Optimizer)
set_silent(model)
optimize!(model)
@test is_solved_and_feasible(model; allow_local = true) #src
upper_cost = objective_value(model)

# ## A lower bound with SumOfSquares
#
# To get a lower bound, we only need to change the optimizer of the model.
# We use the first order of the hierarchy, which is the default for a quadratic
# problem. There are 118 variables, so a dense Gram matrix would have 119 rows.
# With `Sparsity.Variable()`, it is replaced by one small block for each clique
# of variables.

import Clarabel
sdp_solver = optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
set_optimizer(
    model,
    () -> SumOfSquares.Optimizer(sdp_solver; sparsity = Sparsity.Variable()),
)
optimize!(model)
@test termination_status(model) == MOI.OPTIMAL #src
@test objective_bound(model) ≈ upper_cost rtol = 1e-5 #src
objective_bound(model)

# The lower bound matches the cost found by Ipopt, so this operating point is
# globally optimal up to the tolerances of the solvers.

upper_cost - objective_bound(model)

# ## Diagnosing the relaxation with facial reduction
#
# The bound is good but is the semidefinite program well-posed?
# Interior-point solvers rely on strict feasibility, that is, on the existence
# of a feasible solution with positive definite matrices. If the
# constraints force some of these matrices to be singular, facial reduction finds
# it and replaces them by smaller ones [PermenterParrilo2018](@cite).
# To use it, we wrap the semidefinite solver in `FacialReduction.Optimizer`.

function solve_with_facial_reduction!(model; kws...)
    solver() = FacialReduction.Optimizer(sdp_solver)
    set_optimizer(model, () -> SumOfSquares.Optimizer(solver; kws...))
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL #src
    return unsafe_backend(model).relaxation
end

relaxation = solve_with_facial_reduction!(model; sparsity = Sparsity.Variable())
num_reductions = MOI.get(relaxation, FacialReduction.ReductionCount())
@test num_reductions == 1 #src

# There was something to reduce! The reduced program has the same optimal value
# so we could stop here. However, a reduction is often the symptom of an issue
# in the formulation so let's find out where it comes from.
# The proof that the matrices are singular is available as an additional
# dual result.

dual_status(relaxation; result = 2)

# The dual of the Gram matrix is a moment matrix. A nonzero entry on the
# diagonal of the moment matrix of the certificate means that the corresponding
# diagonal entry of the Gram matrix is zero for every feasible solution.
# We print the names that PowerModels gave to the corresponding variables.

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
@test reduced == ["0_$v[$i]" for v in ("pg", "qg") for i in 1:4] #src

# The certificate points to the active power `pg` and reactive power `qg` of the
# generators 1 to 4. What is special about them?
# Their cost is linear and they appear linearly in the power balance:

objective_function(model)

# And their limits are given as two linear inequalities:

pg = PowerModels.var(pm, :pg, 1)
lower_bound(pg), upper_bound(pg)

# So the monomial `pg^2` does not appear anywhere in the problem. In
# the relaxation, it can only come from the Gram matrix, in the
# diagonal entry for `pg`. This entry must therefore be zero, and so must its
# row and its column.
#
# From the point of view of moments, nothing prevents the second moment of `pg`
# from being arbitrarily large. This is the actual modeling issue: the
# generator has limits but the relaxation only applies them to the mean of `pg`.
#
# Generator 5 is not in the list because it is alone at the end of a branch.
# The power balance makes its power equal to the flow in this branch, whose
# square appears in the thermal limit.

# ## Choosing a better certificate
#
# By default, `SumOfSquares.Optimizer` uses a Putinar certificate: each
# inequality has its own Sum-of-Squares multiplier. For the interval `l ≤ p ≤ u`,
# the multipliers of `p - l` and `u - p` are constants at the first order.
# Instead, `Certificate.IntervalProducts` uses one multiplier for the product
# `(p - l) * (u - p) ≥ 0`. This describes the same interval but now `p^2`
# appears, so the second moment of `p` is bounded. If `l == u`, as for the active
# power of generators 3 to 5, it uses the equality `p == l`.

num_multipliers(relaxation) =
    length(lagrangian_multipliers(relaxation[:certificate]))
putinar_multipliers = num_multipliers(relaxation)

#-

relaxation = solve_with_facial_reduction!(
    model;
    sparsity = Sparsity.Variable(),
    certificate = Certificate.IntervalProducts,
)
num_reductions = MOI.get(relaxation, FacialReduction.ReductionCount())
@test num_reductions == 0 #src
@test objective_bound(model) ≈ upper_cost rtol = 1e-5 #src

# There is nothing left to reduce. As a bonus, there are fewer multipliers and
# the bound is still tight:

interval_multipliers = num_multipliers(relaxation)
@test interval_multipliers < putinar_multipliers #src
putinar_multipliers, interval_multipliers, objective_bound(model)

# ## Removing redundant bounds
#
# Facial reduction drew our attention to the bounds on the generators.
# Which other variables have bounds? PowerModels bounds the real and imaginary
# parts of the voltages by `±vmax` and the branch flows by `±rate_a`.

vr = PowerModels.var(pm, :vr, 1)
lower_bound(vr), upper_bound(vr)

# These bounds are different. They are not detected by facial reduction because
# the squares of these variables already appear in the constraints
# `vr^2 + vi^2 ≤ vmax^2` and `p^2 + q^2 ≤ rate_a^2`. But this also means that the
# bounds are duplicates: they are implied by these constraints.
# This is even true in the relaxation, as
# `E[vr]^2 ≤ E[vr^2] ≤ E[vr^2 + vi^2] ≤ vmax^2`.
# They can guide a local solver but they only add multipliers to our relaxation,
# so we remove them.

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
@test num_reductions == 0 #src
@test objective_bound(model) ≈ upper_cost rtol = 1e-5 #src

# The bound is unchanged and we have about a third of the multipliers that we
# started with.

final_multipliers = num_multipliers(relaxation)
@test (putinar_multipliers, interval_multipliers, final_multipliers) == (344, 223, 115) #src
final_multipliers, objective_bound(model)

# ## Smaller blocks
#
# The cost of solving the relaxation is mostly driven by the size of
# the largest block of the Gram matrix.

block_sizes(relaxation) =
    [length(b.basis) for b in gram_matrix(relaxation[:certificate]).blocks]
@test maximum(block_sizes(relaxation)) == 7 #src
maximum(block_sizes(relaxation))

# For larger networks, `Sparsity.VariableMonomial()` also exploits the sparsity
# of the monomials inside each clique of variables. The blocks are smaller but
# the bound may be weaker.

relaxation = solve_with_facial_reduction!(
    model;
    sparsity = Sparsity.VariableMonomial(),
    certificate = Certificate.IntervalProducts,
)
@test maximum(block_sizes(relaxation)) == 5 #src
@test MOI.get(relaxation, FacialReduction.ReductionCount()) == 0 #src
@test objective_bound(model) ≈ 2177.085 atol = 0.01 #src
maximum(block_sizes(relaxation)), objective_bound(model)

# The gap with the cost found by Ipopt is still less than 0.1%:

gap = 100 * (upper_cost - objective_bound(model)) / upper_cost
@test 0 < gap < 0.1 #src
gap
