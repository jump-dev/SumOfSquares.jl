module Sparsity

import MutableArithmetics as MA
import StarAlgebras as SA
import MathOptInterface as MOI
import SparseArrays
import MultivariatePolynomials as MP
const _APL = MP.AbstractPolynomialLike
import MultivariateBases as MB
using SemialgebraicSets

include("ChordalExtensionGraph.jl")
using .ChordalExtensionGraph: ChordalCompletion, ClusterCompletion
export ChordalCompletion, ClusterCompletion

import SumOfSquares

export SignSymmetry
abstract type Pattern end
struct NoPattern <: Pattern end

_equalities(::Nothing) = tuple()
_equalities(::FullSpace) = tuple()
_equalities(domain::AbstractAlgebraicSet) = equalities(domain)
_equalities(domain::BasicSemialgebraicSet) = _equalities(domain.V)

include("xor_space.jl")
include("sign.jl")
include("variable.jl")
include("monomial.jl")

include("variable_monomial.jl")

include("preorder.jl")
include("ideal.jl")

end
