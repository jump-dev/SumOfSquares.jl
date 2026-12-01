using LinearAlgebra, SparseArrays, Test

using MultivariatePolynomials
using SumOfSquares

# Taken from JuMP/test/solvers.jl
function try_import(name::Symbol)
    try
        @eval import $name
        return true
    catch e
        return false
    end
end

if try_import(:DynamicPolynomials)
    import DynamicPolynomials.@polyvar
    import DynamicPolynomials.@ncpolyvar
else
    if try_import(:TypedPolynomials)
        import TypedPolynomials.@polyvar
    else
        error(
            "No polynomial implementation installed : Please install TypedPolynomials or DynamicPolynomials",
        )
    end
end

include("certificate.jl")
include("quotient_gram_filter.jl")

include("gram_matrix.jl")

include("nc.jl")
include("sets.jl")
include("rounding.jl")

include("variable.jl")
include("constraint.jl")
include("Bridges/Bridges.jl")

include("Mock/mock_tests.jl")

# Tests needing a solver
# FIXME these tests should be converted to Literate and moved to `examples` or
# converted to be used with `MockOptimizer` and moved to `test/Tests`
include("optimizer.jl")
include("interval_products.jl")
include("facial_reduction.jl")
include("solvers.jl")
include("sospoly.jl")
include("sosquartic.jl")
include("equalitypolyconstr.jl")
