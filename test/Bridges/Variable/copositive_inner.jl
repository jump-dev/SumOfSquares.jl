module TestVariableCopositiveInner

using Test
using SumOfSquares

function runtests()
    for name in names(@__MODULE__; all = true)
        if startswith("$(name)", "test_")
            @testset "$(name)" begin
                getfield(@__MODULE__, name)()
            end
        end
    end
    return
end

function test_variable_primal()
    inner = MOI.Utilities.MockOptimizer(
        MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}()),
    )
    bridged = MOI.Bridges.Variable.SingleBridgeOptimizer{
        SumOfSquares.Bridges.Variable.CopositiveInnerBridge{Float64},
    }(
        inner,
    )
    set = SumOfSquares.CopositiveInnerCone(
        MOI.PositiveSemidefiniteConeTriangle(3),
    )
    variables, _ = MOI.add_constrained_variables(bridged, set)
    inner_variables = MOI.get(inner, MOI.ListOfVariableIndices())
    # The bridge adds the matrix variables first, then the nonnegative
    # variables for the off-diagonal entries.
    for (i, variable) in enumerate(inner_variables)
        MOI.set(inner, MOI.VariablePrimal(), variable, Float64(i))
    end
    # Diagonal entries are the matrix variables alone, off-diagonal entries
    # additionally include the corresponding nonnegative variable:
    # (1, 2) -> 2 + 7, (1, 3) -> 4 + 8, (2, 3) -> 5 + 9.
    @test MOI.get.(bridged, MOI.VariablePrimal(), variables) ==
          [1.0, 9.0, 3.0, 12.0, 14.0, 6.0]
    return
end

end  # module

TestVariableCopositiveInner.runtests()
