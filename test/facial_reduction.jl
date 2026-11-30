module TestFacialReduction

import Clarabel
import DynamicPolynomials
import JuMP
import LinearAlgebra as LA
import SumOfSquares
using Test

const MOI = JuMP.MOI
const FR = SumOfSquares.FacialReduction

function model(; limit = typemax(Int))
    m = JuMP.Model(
        () -> FR.Optimizer(Clarabel.Optimizer; max_reductions = limit),
    )
    JuMP.set_silent(m)
    return m
end

function two_pass(cross, limit = 5)
    m = model(; limit)
    X = JuMP.@variable(m, X[1:3, 1:3], PSD)
    C = JuMP.VariableInSetRef(X)
    a = JuMP.@constraint(m, X[1, 1] == 0)
    b = JuMP.@constraint(m, X[2, 2] + 4 * X[1, cross] == 0)
    c = JuMP.@constraint(m, X[3, 3] == 1)
    JuMP.@objective(m, Max, 2 * X[3, 3] + 1)
    JuMP.optimize!(m)
    @test JuMP.is_solved_and_feasible(m)
    @test JuMP.objective_value(m) ≈ 3
    @test JuMP.result_count(m) == 2
    @test JuMP.dual_status(m; result = 2) == MOI.REDUCTION_CERTIFICATE
    @test JuMP.primal_status(m; result = 2) == MOI.NO_SOLUTION
    @test JuMP.dual_status(m; result = 3) == MOI.NO_SOLUTION
    @test JuMP.dual_objective_value(m; result = 2) == 0
    Y = Matrix(JuMP.dual(C; result = 2))
    u, v, w = [JuMP.dual(k; result = 2) for k in (a, b, c)]
    residual = Y + LA.Diagonal([u, v, w])
    residual[1, cross] += 2v
    residual[cross, 1] += 2v
    @test LA.norm(residual) < 1e-8
    @test abs(w) < 1e-8
    @test LA.eigmin(LA.Symmetric(Y)) >= -1e-9
    return MOI.get(m, FR.ReductionCount()), MOI.get(m, FR.ReducedFace(), C), Y
end

@testset "Successive faces in original coordinates" begin
    for (cross, cert_rank) in [(2, 2), (3, 1)]
        passes, face, Y = two_pass(cross)
        @test passes == 2
        @test face == reshape([0, 0, 1], 3, 1)
        @test LA.rank(Y; atol = 1e-9) == cert_rank
    end
    passes, face, Y = two_pass(2, 1)
    @test passes == 1
    @test face == [0 0; 1 0; 0 1]
    @test LA.rank(Y; atol = 1e-9) == 1
end

@testset "Deepest certifiable prefix" begin
    m = model()
    X = JuMP.@variable(m, X[1:4, 1:4], PSD)
    C = JuMP.VariableInSetRef(X)
    JuMP.@constraint(m, X[1, 1] == 0)
    JuMP.@constraint(m, X[2, 2] + 4X[1, 2] == 0)
    JuMP.@constraint(m, X[3, 3] + 2X[2, 4] == 0)
    JuMP.@constraint(m, X[4, 4] == 1)
    JuMP.optimize!(m)
    @test MOI.get(m, FR.ReductionCount()) == 3
    @test MOI.get(m, FR.ReducedFace(), C) == reshape([0, 0, 0, 1], 4, 1)
    Y = JuMP.dual(C; result = 2)
    @test LA.isposdef(Y[1:2, 1:2])
    @test iszero(Y[:, 3:4])
end

@testset "Signed face and original dual recovery" begin
    for s in (-1, 1)
        m = model()
        X = JuMP.@variable(m, X[1:2, 1:2], PSD)
        C = JuMP.VariableInSetRef(X)
        a = JuMP.@constraint(m, X[1, 1] + X[2, 2] - 2s * X[1, 2] == 0)
        JuMP.@objective(m, Min, X[2, 2])
        JuMP.optimize!(m)
        @test JuMP.is_solved_and_feasible(m; dual = true)
        @test MOI.get(m, FR.ReductionCount()) == 1
        U = MOI.get(m, FR.ReducedFace(), C)
        @test U * U' == [1 s; s 1]
        Y = JuMP.dual(C)
        @test LA.eigmin(Y) > -1e-7
        @test Y + JuMP.dual(a) * [1 -s; -s 1] ≈ [0 0; 0 1] atol = 1e-7
        @test JuMP.dual_objective_value(m) ≈ JuMP.objective_value(m) atol = 1e-7
        @test JuMP.value.(X) ≈ zeros(2, 2) atol = 1e-7
    end
end

@testset "Nonattained original dual" begin
    m = model()
    X = JuMP.@variable(m, X[1:2, 1:2], PSD)
    JuMP.@constraint(m, X[1, 1] == 0)
    JuMP.@constraint(m, X[2, 2] == 1)
    JuMP.@objective(m, Min, 2X[1, 2])
    JuMP.optimize!(m)
    @test JuMP.termination_status(m) == MOI.OPTIMAL
    @test JuMP.primal_status(m) == MOI.FEASIBLE_POINT
    @test JuMP.value.(X) ≈ [0 0; 0 1] atol = 1e-7
    @test JuMP.dual_status(m) == MOI.NO_SOLUTION
    @test JuMP.dual_status(m; result = 2) == MOI.REDUCTION_CERTIFICATE
end

@testset "Strict feasibility, bounds and limits" begin
    m = model()
    x = JuMP.@variable(m, x >= 1)
    JuMP.@constraint(m, [x 0; 0 1e-12] in JuMP.PSDCone())
    JuMP.@objective(m, Min, x)
    JuMP.optimize!(m)
    @test JuMP.result_count(m) == 1
    @test MOI.get(m, FR.ReductionCount()) == 0
    @test JuMP.value(x) ≈ 1 atol = 1e-7
    @test JuMP.dual(JuMP.LowerBoundRef(x)) ≈ 1 atol = 1e-7
    @test_throws ArgumentError FR.Optimizer(
        Clarabel.Optimizer;
        max_reductions = -1,
    )
    JuMP.set_optimizer_attribute(m, FR.MaxReductions(), 0)
    @test JuMP.get_optimizer_attribute(m, FR.MaxReductions()) == 0
    JuMP.fix(x, 0.0; force = true)
    JuMP.optimize!(m)
    @test MOI.get(m, FR.ReductionCount()) == 0
    @test JuMP.result_count(m) == 1
end

@testset "Pass limit and search cone" begin
    searched = Ref(0)
    function search_solver()
        searched[] += 1
        return Clarabel.Optimizer()
    end
    m = JuMP.Model(
        () -> FR.Optimizer(
            Clarabel.Optimizer;
            search_solver,
            search_cones = FR.DD,
        ),
    )
    JuMP.set_silent(m)
    X = JuMP.@variable(m, X[1:2, 1:2], PSD)
    JuMP.@constraint(m, X[1, 1] + 4X[1, 2] + 4X[2, 2] == 0)
    JuMP.set_optimizer_attribute(m, FR.MaxReductions(), 0)
    JuMP.optimize!(m)
    @test searched[] == 0
    JuMP.set_optimizer_attribute(m, FR.MaxReductions(), 2)
    JuMP.optimize!(m)
    # The only exposing ray is (1, 2)(1, 2)', outside the DD cone.
    @test searched[] == 1
    @test MOI.get(m, FR.ReductionCount()) == 0
    @test JuMP.result_count(m) == 1
end

@testset "Weighted and dense exposing matrices" begin
    DD = SumOfSquares.DiagonallyDominantConeTriangle
    SDD = SumOfSquares.ScaledDiagonallyDominantConeTriangle
    PSD = MOI.PositiveSemidefiniteConeTriangle
    for (v, choices, expected, searches) in (
        ([1, 2, 0], DD, 0, 1),
        ([1, 2, 0], SDD, 1, 1),
        ([3, 1, 0], SDD, 1, 1),
        ([1, 2, 0], nothing, 1, 2),
        ([1, 2, 3], SDD, 0, 1),
        ([1, 2, 3], PSD, 1, 1),
        ([1, 2, 3], (DD, SDD, PSD), 1, 3),
    )
        called = Ref(0)
        search_solver = function ()
            called[] += 1
            return Clarabel.Optimizer()
        end
        m = JuMP.Model(
            () -> FR.Optimizer(
                Clarabel.Optimizer;
                search_solver,
                max_reductions = 1,
            ),
        )
        JuMP.set_silent(m)
        if !isnothing(choices)
            JuMP.set_optimizer_attribute(m, FR.SearchCones(), choices)
        end
        X = JuMP.@variable(m, X[1:3, 1:3], PSD)
        C = JuMP.VariableInSetRef(X)
        a = JuMP.@constraint(
            m,
            sum(v[i] * v[j] * X[i, j] for i in 1:3, j in 1:3) == 0
        )
        b = JuMP.@constraint(m, X[3, 3] == 1)
        JuMP.@objective(m, Min, X[3, 3])
        JuMP.optimize!(m)
        @test called[] == searches
        @test MOI.get(m, FR.ReductionCount()) == expected
        @test JuMP.result_count(m) == 1 + expected
        if expected == 1
            U = MOI.get(m, FR.ReducedFace(), C)
            @test size(U) == (3, 2)
            @test iszero(v' * U)
            @test U[2:3, :] == LA.I(2)
            @test JuMP.is_solved_and_feasible(m; dual = true)
            @test LA.norm(JuMP.value.(X) * v) < 1e-7
            @test JuMP.value(b) ≈ 1
            @test JuMP.dual_status(m; result = 2) == MOI.REDUCTION_CERTIFICATE
            Y = JuMP.dual(C; result = 2)
            @test LA.tr(Y) > 0
            @test Y ≈ -JuMP.dual(a; result = 2) * v * v'
            @test abs(JuMP.dual(b; result = 2)) < 1e-8
            Z = JuMP.dual(C)
            @test LA.eigmin(Z) >= -1e-7
            @test Z + JuMP.dual(a) * v * v' ≈
                  LA.Diagonal([0, 0, 1-JuMP.dual(b)]) atol = 1e-7
        end
    end
    opt = FR.Optimizer(Clarabel.Optimizer)
    @test MOI.get(opt, FR.SearchCones()) == (DD, SDD)
    @test_throws ArgumentError MOI.set(opt, FR.SearchCones(), ())
    @test_throws ArgumentError MOI.set(opt, FR.SearchCones(), (PSD, MOI.Zeros))
end

@testset "Combine extreme witnesses in one pass" begin
    function search_solver()
        mock = MOI.Utilities.MockOptimizer(MOI.Utilities.Model{Float64}())
        MOI.Utilities.set_mock_optimize!(
            mock,
            m -> MOI.Utilities.mock_optimize!(m, [1.0, 0.0, 0.0]),
            m -> MOI.Utilities.mock_optimize!(m, [0.0, 1.0, 0.0]),
        )
        return mock
    end
    m = JuMP.Model(
        () -> FR.Optimizer(
            JuMP.optimizer_with_attributes(
                Clarabel.Optimizer,
                MOI.Silent() => true,
            );
            search_solver,
            max_reductions = 1,
        ),
    )
    x = JuMP.@variable(m, x)
    # Two orthant coordinates are identically zero. A simplex search can
    # return a vertex of the unit-trace slice, exposing only one at a time.
    c = JuMP.@constraint(m, [0, 0, x] in MOI.Nonnegatives(3))
    JuMP.@objective(m, Min, x)
    JuMP.optimize!(m)
    @test MOI.get(m, FR.ReducedFace(), c) == reshape([0, 0, 1], 3, 1)
    @test all(>(0), JuMP.dual(c; result = 2)[1:2])
end

@testset "Further reduction inside a dense face" begin
    m = model()
    JuMP.set_optimizer_attribute(
        m,
        FR.SearchCones(),
        MOI.PositiveSemidefiniteConeTriangle,
    )
    X = JuMP.@variable(m, X[1:4, 1:4], PSD)
    C = JuMP.VariableInSetRef(X)
    JuMP.@constraint(m, sum(X[i, j] for i in 1:3, j in 1:3) == 0)
    JuMP.@constraint(m, X[2, 2] + 2sum(X[i, 4] for i in 1:3) == 0)
    JuMP.@constraint(m, X[4, 4] == 1)
    JuMP.@objective(m, Min, X[3, 3])
    JuMP.optimize!(m)
    @test MOI.get(m, FR.ReductionCount()) == 2
    U = MOI.get(m, FR.ReducedFace(), C)
    @test U == [-1 0; 0 0; 1 0; 0 1]
    @test JuMP.objective_value(m) ≈ 0 atol = 1e-7
    @test JuMP.dual_status(m; result = 2) == MOI.REDUCTION_CERTIFICATE
    @test LA.rank(JuMP.dual(C; result = 2); atol = 1e-8) == 1
end

@testset "Mixed cones and rays" begin
    for feasible in (true, false)
        m = model()
        X = JuMP.@variable(m, X[1:2, 1:2], PSD)
        x = JuMP.@variable(m, x)
        c = JuMP.@constraint(m, [x, 1.0] in MOI.Nonnegatives(2))
        a = JuMP.@constraint(m, X[1, 1] + X[2, 2] + x == 0)
        if feasible
            t = JuMP.@variable(m, t)
            JuMP.@objective(m, Max, t + 10)
        else
            bound = JuMP.@constraint(m, x >= 1)
        end
        JuMP.optimize!(m)
        @test MOI.get(m, FR.ReductionCount()) == 1
        @test size(MOI.get(m, FR.ReducedFace(), JuMP.VariableInSetRef(X))) ==
              (2, 0)
        @test JuMP.dual_status(m; result = 2) == MOI.REDUCTION_CERTIFICATE
        y = JuMP.dual(c; result = 2)
        @test y[1] > 0
        if feasible
            @test MOI.get(m, FR.ReducedFace(), c) == reshape([0, 1], 2, 1)
            @test y[2] == 0
            @test y[1] ≈ -JuMP.dual(a; result = 2)
            @test JuMP.termination_status(m) == MOI.DUAL_INFEASIBLE
            @test JuMP.primal_status(m) == MOI.INFEASIBILITY_CERTIFICATE
            @test JuMP.value(c)[2] == 0
        else
            @test y[2] ≈ JuMP.dual(bound; result = 2)
            @test y[1] + JuMP.dual(a; result = 2) + y[2] ≈ 0 atol = 1e-8
            @test JuMP.termination_status(m) == MOI.INFEASIBLE
            @test JuMP.dual_status(m) == MOI.INFEASIBILITY_CERTIFICATE
        end
    end
end

@testset "SOSModel Gram constraint" begin
    m = SumOfSquares.SOSModel(() -> FR.Optimizer(Clarabel.Optimizer))
    JuMP.set_silent(m)
    DynamicPolynomials.@polyvar x
    t = JuMP.@variable(m, t)
    # With this explicit basis the missing constant term forces a zero row.
    basis = SumOfSquares.MB.SubBasis{SumOfSquares.MB.Monomial}([x^0, x])
    c = JuMP.@constraint(
        m,
        x^2 - t * x in SumOfSquares.SOSCone(),
        basis = basis
    )
    JuMP.@objective(m, Max, t)
    JuMP.optimize!(m)
    @test JuMP.is_solved_and_feasible(m)
    @test abs(JuMP.value(t)) < 1e-7
    @test MOI.get(m, FR.ReductionCount()) == 1
    @test JuMP.dual_status(m; result = 2) == MOI.REDUCTION_CERTIFICATE
    @test Matrix(SumOfSquares.gram_matrix(c).Q) ≈ [0 0; 0 1] atol = 1e-7
end

end
