# # Certificate

#md # [![](https://mybinder.org/badge_logo.svg)](@__BINDER_ROOT_URL__/generated/Extension/certificate.ipynb)
#md # [![](https://img.shields.io/badge/show-nbviewer-579ACA.svg)](@__NBVIEWER_ROOT_URL__/generated/Extension/certificate.ipynb)
# **Contributed by**: Benoît Legat

# ## Introduction

# Consider the polynomial optimization problem (a variation from [Lasserre2009; Example 2.2](@cite)) of
# minimizing the polynomial $x^3 - x^2 + 2xy - y^2 + y^3$
# over the polyhedron defined by the inequalities $x \ge 0, y \ge 0$ and $x + y \geq 1$.

using Test #src
using DynamicPolynomials
@polyvar x y
p = x^3 - x^2 + 2x*y - y^2 + y^3 + x^3 * y
using SumOfSquares
S = @set x >= 0 && y >= 0 && x^2 + y^2 >= 2

# We will now see how to find the optimal solution using Sum of Squares Programming.
# We first need to pick an SDP solver, see [here](https://jump.dev/JuMP.jl/stable/installation/#Supported-solvers) for a list of the available choices.
# Note that SumOfSquares generates a *standard form* SDP (i.e., SDP variables
# and equality constraints) while Clarabel expects a *geometric form* SDP (i.e.,
# free variables and symmetric matrices depending affinely on these variables
# constrained to belong to the PSD cone).
# JuMP will transform the standard from to the geometric form will create the PSD
# variables as free variables and then constrain then to be PSD.
# While this will work, since the dual of a standard from is in in geometric form,
# dualizing the problem will generate a smaller SDP.
# We use therefore `Dualization.dual_optimizer` so that Clarabel solves the dual problem.

import Clarabel
using Dualization
solver = dual_optimizer(Clarabel.Optimizer)

# A Sum-of-Squares certificate that $p \ge \alpha$ over the domain `S`, ensures that $\alpha$ is a lower bound to the polynomial optimization problem.
# The following program searches for the largest lower bound.

model = SOSModel(solver)
@variable(model, α)
@objective(model, Max, α)
@constraint(model, c, p >= α, domain = S)
optimize!(model)

# We can see that the problem is infeasible, meaning that no lower bound was found.

@test termination_status(model) == MOI.INFEASIBLE #src
@test dual_status(model) == MOI.INFEASIBILITY_CERTIFICATE #src
solution_summary(model)

# We now define the Schmüdgen's certificate:

import StarAlgebras as SA
import MultivariateBases as MB
const SOS = SumOfSquares
const SOSC = SOS.Certificate
struct Schmüdgen{IC<:SOSC.AbstractIdealCertificate,CT<:SOS.SOSLikeCone,B<:SA.AbstractBasis} <: SOSC.AbstractPreorderCertificate
    ideal_certificate::IC
    cone::CT
    basis::B
    maxdegree::Int
end

SOSC.cone(certificate::Schmüdgen) = certificate.cone

function SOSC.preprocessed_domain(::Schmüdgen, domain::BasicSemialgebraicSet, p)
    return SOSC.with_variables(domain, p)
end

function SOSC.preorder_indices(::Schmüdgen, domain::SOSC.WithVariables)
    n = length(domain.inner.p)
    if n >= Sys.WORD_SIZE
        error("There are $(2^n - 1) products in Schmüdgen's certificate, they cannot even be indexed with `$Int`.")
    end
    return map(SOSC.PreorderIndex, 1:(2^n-1))
end

function SOSC.multiplier_basis(certificate::Schmüdgen, index::SOSC.PreorderIndex, domain::SOSC.WithVariables)
    q = SOSC.generator(certificate, index, domain)
    return SOSC.maxdegree_gram_basis(certificate.basis, variables(domain), SOSC.multiplier_maxdegree(certificate.maxdegree, q))
end
function SOSC.multiplier_basis_type(::Type{Schmüdgen{IC, CT, BT}}, ::Type{M}) where {IC,CT,BT,M}
    return MB.explicit_basis_type(BT)
end

function SOSC.generator(::Schmüdgen, index::SOSC.PreorderIndex, domain::SOSC.WithVariables)
    I = [i for i in eachindex(domain.inner.p) if !iszero(index.value & (1 << (i - 1)))]
    return prod([domain.inner.p[i] for i in eachindex(domain.inner.p) if !iszero(index.value & (1 << (i - 1)))])
end

SOSC.ideal_certificate(certificate::Schmüdgen) = certificate.ideal_certificate
SOSC.ideal_certificate(::Type{<:Schmüdgen{IC}}) where {IC} = IC

SOS.matrix_cone_type(::Type{<:Schmüdgen{IC, CT}}) where {IC, CT} = SOS.matrix_cone_type(CT)

# Let's try again with our the Schmüdgen certificate:

model = SOSModel(solver)
@variable(model, α)
@objective(model, Max, α)
basis = MB.FullBasis{MB.Monomial}(x * y)
ideal_certificate = SOSC.Newton(SOSCone(), basis, basis, tuple())
certificate = Schmüdgen(ideal_certificate, SOSCone(), basis, maxdegree(p))
@constraint(model, c, p >= α, domain = S, certificate = certificate)
optimize!(model)
@test termination_status(model) == MOI.OPTIMAL #src
@test primal_status(model) == MOI.FEASIBLE_POINT #src
@test objective_value(model) ≈ 0.8284 rtol=1e-3 #src
@test length(lagrangian_multipliers(c)) == 7 #src
@test last(lagrangian_generators(c)) == prod(inequalities(S)) #src
solution_summary(model)

# The same custom certificate can be passed to the optimizer. Building it
# from the default Putinar certificate picks up the optimizer's polynomial
# variables and truncation degree.

function schmudgen(default)
    ic = SOSC.ideal_certificate(default)
    return Schmüdgen(ic, SOSCone(), MB.implicit_basis(ic), default.maxdegree)
end
pop = Model(() -> SOS.Optimizer(solver; certificate = schmudgen))
@variable(pop, v[1:2] >= 0)
@constraint(pop, v[1]^2 + v[2]^2 >= 2)
@objective(pop, Min, p([x, y] => v))
optimize!(pop)
@test objective_bound(pop) ≈ 0.8284 rtol=1e-3 #src
objective_bound(pop)

# ## Choosing the generators for a QCQP relaxation
#
# The optimizer accepts a certificate object or a function that wraps the
# default certificate, which already knows the polynomial variables, degree
# and sparsity pattern. Here the JuMP variable keeps both of its bounds.
# The certificate puts singleton intervals in the equality ideal. To select
# particular factors, pass `certificate = c -> SOSC.IntervalProducts(c; select)`,
# where `select(g)` returns true for each factor to consider.

qcqp = Model(() -> SOS.Optimizer(Clarabel.Optimizer; certificate = SOSC.IntervalProducts))
@variable(qcqp, -1 <= u <= 1)
@objective(qcqp, Max, u^2)
optimize!(qcqp)
@test objective_bound(qcqp) ≈ 1 atol = 1e-6 #src
objective_bound(qcqp)

# At order one the two linear generators have constant SOS multipliers.
# They only constrain the first moment to lie in the interval. The moment
# matrix allows a first moment of zero and an arbitrarily large second
# moment, so those two generators give no upper bound on this objective.
# The single generator `(1 + u) * (1 - u)` gives the sharp bound immediately.
# To see the degree advantage, write `g = u - l`, `h = r - u`, and
# `w = r - l > 0`. Then `w*g = g² + g*h` and `w*h = h² + g*h`.
# In a dense certificate of even degree, every SOS multiplier allowed on
# either linear factor can therefore be absorbed into the free SOS and the
# multiplier on the product at the same order. Conversely,
# `w*g*h = g*h² + h*g²` uses degree three to certify a quadratic.
# Sparse Gram bases may exclude the squares needed by these identities.
#
# The Markov–Lukács theorem gives a degree-preserving
# representation on a nondegenerate interval. Even degrees use the interval
# product and odd degrees use the two linear factors with SOS multipliers.
# See [Parrilo, Theorem 3.72](https://sites.math.washington.edu/~thomas/frg/frgbook/SIAMBookFinalvNov12-2012.pdf#page=102).
