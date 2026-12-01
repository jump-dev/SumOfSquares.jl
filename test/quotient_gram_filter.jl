module TestQuotientGramFilter

using Test
using DynamicPolynomials
using SumOfSquares
import Clarabel
import MultivariateBases as MB
import SparseArrays

@testset "Remove diagonals revealed by a previous cut" begin
    @polyvar x y z
    basis = MB.FullBasis{MB.Monomial}([x, y, z])
    cert = Sparsity.Ideal(
        Sparsity.Variable(filter_zero_diagonals = true),
        basis,
        basis,
        SOSCone(),
        2,
        (),
    )
    sub(mons) = MB.SubBasis{MB.Monomial}(monomial_vector(mons))
    ambient = sub([x^2, x*y, y^2, z^2])
    grams = [sub([x, y]), sub([z])]
    # First x² forces the x row to vanish. Then xy + z² forces the z
    # row to vanish. The nonzero right-hand side retains y.
    rows = Dict(x^2 => 1, x*y => 2, z^2 => 2, y^2 => 3)
    idx = [rows[m] for m in MB.keys_as_monomials(ambient)]
    projection = SparseArrays.sparse(idx, 1:4, ones(4), 3, 4)
    quotient = MB.QuotientBasis(ambient, projection)
    filter(weights) = Sparsity._filter_gram_bases(
        cert,
        MOI.PositiveSemidefiniteConeTriangle,
        quotient,
        [0, 0, 1],
        grams,
        weights,
    )
    reduced = filter([1, 1])
    @test MB.keys_as_monomials(reduced[1]) == [y]
    @test isempty(reduced[2])
    @test filter([1, 2]) === grams
end

@testset "Prune sparse Gram bases after quotient reduction" begin
    @polyvar x y
    domain = @set y^2 == 1 && y + 2 >= 0
    for pattern in (Sparsity.Variable, Sparsity.VariableMonomial)
        for enabled in (false, true), free_square in (false, true)
            model = SOSModel(
                optimizer_with_attributes(
                    Clarabel.Optimizer,
                    "verbose" => false,
                ),
            )
            @variable(model, a)
            @variable(model, b)
            p = 1 - a + b * x
            if free_square
                @variable(model, t == 1)
                p += t * x^2
            end
            c = @constraint(
                model,
                p in SOSCone(),
                domain = domain,
                maxdegree = 2,
                sparsity = pattern(filter_zero_diagonals = enabled)
            )
            @objective(model, Max, a)
            optimize!(model)
            @test termination_status(model) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL)
            @test objective_value(model) ≈ 1 atol = 1e-5
            grams = gram_matrix(c).blocks
            @test any(g -> x in MB.keys_as_monomials(g.basis), grams) ==
                  (!enabled || free_square)
            # Modulo y² = 1, the constant and y² contribute to the same row.
            @test any(g -> y in MB.keys_as_monomials(g.basis), grams)
        end
    end
end

end
