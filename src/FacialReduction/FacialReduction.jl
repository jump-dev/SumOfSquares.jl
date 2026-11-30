module FacialReduction

import JuMP
import LinearAlgebra as LA
import MathOptInterface as MOI
import SparseArrays as SP
const Q = Rational{BigInt}
const PSD = MOI.PositiveSemidefiniteConeTriangle
const Cone = Union{PSD,MOI.Zeros,MOI.Nonnegatives}
const VF = Union{MOI.VectorOfVariables,MOI.VectorAffineFunction{Float64}}
const SF = Union{MOI.VariableIndex,MOI.ScalarAffineFunction{Float64}}

"""
    MaxReductions()

Maximum number of successful reduction passes before solving the current SDP.
"""
struct MaxReductions <: MOI.AbstractOptimizerAttribute end

"""
    ReducedFace()

Constraint attribute on native vector cones, available after optimization.
For a PSD block, the columns of the returned matrix span its retained face:
the original slack is `U * Z * U'` with `Z ⪰ 0`. For an orthant they select
the surviving coordinates. Each matrix is in the original block coordinates.
"""
struct ReducedFace <: MOI.AbstractConstraintAttribute end
MOI.is_set_by_optimize(::ReducedFace) = true

"""Number of successful reduction passes in the last solve."""
struct ReductionCount <: MOI.AbstractModelAttribute end
MOI.is_set_by_optimize(::ReductionCount) = true

include("faces.jl")
include("search.jl")
include("lifting.jl")
include("optimizer.jl")

end
