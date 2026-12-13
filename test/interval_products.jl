module TestIntervalProducts

using Test
using DynamicPolynomials
using SumOfSquares
import Clarabel
import MultivariateBases as MB

@testset "Interval generators" begin
    @polyvar x y
    pair(gs) = first(Certificate._interval_products(gs, Returns(true)))
    gs = [x - 2, 1 - x, x + y, y^2, 3 - x - y, 4 - x]
    @test pair(gs) == [(x - 2) * (4 - x), 1 - x, (x + y) * (3 - x - y), y^2]
    @test first(
        Certificate._interval_products(
            [x, 1-x, y, 1-y],
            g -> x in effective_variables(g),
        ),
    ) == [x * (1-x), y, 1-y]
    @test pair([x - 2, 1 - x]) == [x - 2, 1 - x]
    @test Certificate._interval_products([2-x, x-2], Returns(true)) ==
          (typeof(x-2)[], [2-x])
    @test pair([x + 1, x + 2, 1 - x, 2 - x]) ==
          [(1 + x) * (1 - x), (2 + x) * (2 - x)]
end

@testset "Reconstruct a certificate with the actual generators" begin
    @polyvar x
    K = @set x >= -1 && x <= 1
    model = SOSModel(
        optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false),
    )
    basis = MB.FullBasis{MB.Monomial}(x)
    ic = Certificate.MaxDegree(SOSCone(), basis, basis, 2)
    cert = Certificate.IntervalProducts(Certificate.Putinar(ic, ic, 2))
    c = @constraint(model, 2 - x^2 in SOSCone(), domain = K, certificate = cert)
    optimize!(model)
    @test lagrangian_generators(c) == [1-x^2]
    @test polynomial(sos_decomposition(c, K, 1e-8)) ≈ 2-x^2 atol=1e-6
    @test Certificate.IntervalProducts(ic) === ic
    raw = SumOfSquares.Optimizer(
        optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false),
    )
    qcqp = direct_model(MOI.Bridges.full_bridge_optimizer(raw, Float64))
    @variable(qcqp, -1 <= u <= 1)
    @objective(qcqp, Max, u^2)
    # A concrete basis must use the optimizer's polynomial variables.
    ubasis = MB.FullBasis{MB.Monomial}(raw.model.variables[index(u)])
    uic = Certificate.MaxDegree(SOSCone(), ubasis, ubasis, 2)
    concrete = Certificate.IntervalProducts(Certificate.Putinar(uic, uic, 2))
    attr = SumOfSquares.RelaxationCertificate()
    @test MOI.supports(raw, attr)
    set_attribute(qcqp, attr, concrete)
    @test get_attribute(qcqp, attr) === concrete
    optimize!(qcqp)
    @test termination_status(qcqp) == MOI.OPTIMAL
    @test objective_bound(qcqp) ≈ 1 atol = 1e-6
    set_attribute(qcqp, attr, identity)
    @test termination_status(qcqp) == MOI.OPTIMIZE_NOT_CALLED
    @test result_count(qcqp) == 0
end

@testset "Singleton intervals enter the equality ideal" begin
    @polyvar x y
    solver = optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
    for K in ((@set x >= 2 && x <= 2), (@set x >= 2 && x <= 2 && y^2 == 1)),
        (sparsity, gram_type) in (
            (Sparsity.NoPattern(), GramMatrix{Float64}),
            (Sparsity.VariableMonomial(), BlockDiagonalGramMatrix{Float64}),
        )

        model = SOSModel(solver)
        @variable(model, a)
        c = @constraint(
            model,
            x - a in SOSCone(),
            domain = K,
            maxdegree = 2,
            sparsity = sparsity,
            certificate = Certificate.IntervalProducts
        )
        @objective(model, Max, a)
        optimize!(model)
        @test objective_value(model) ≈ 2 atol = 1e-6
        multipliers = lagrangian_multipliers(c)
        @test multipliers isa Vector{<:gram_type}
        @test isempty(multipliers)
        @test length(equalities(constraint_object(c).set.domain)) ==
              length(equalities(K)) + 1
    end
end

@testset "Choose a certificate through the optimizer" begin
    for sp in (Sparsity.NoPattern(), Sparsity.VariableMonomial())
        solver =
            optimizer_with_attributes(Clarabel.Optimizer, "verbose" => false)
        model = Model(
            () -> SumOfSquares.Optimizer(
                solver;
                sparsity = sp,
                certificate = Certificate.IntervalProducts,
            ),
        )
        @variable(model, -1 <= x <= 1)
        @objective(model, Max, x^2)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        @test objective_bound(model) ≈ 1 atol = 1e-6
        cref = unsafe_backend(model).relaxation[:certificate]
        @test length(lagrangian_multipliers(cref)) == 1
        @test (lower_bound(x), upper_bound(x)) == (-1, 1)
    end
end

end
