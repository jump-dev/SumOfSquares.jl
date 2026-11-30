# Optimizers

Polynomial optimization problems are stored in the following model:
```@docs
PolyJuMP.Model
PolyJuMP.Solution
```

Optimizers for polynomial optimization problems:
```@docs
PolyJuMP.AbstractPolynomialOptimizer
PolyJuMP.AbstractRelaxationOptimizer
PolyJuMP.invalidate!
PolyJuMP.nonnegativity_cone
PolyJuMP.matrix_nonnegativity_cone
PolyJuMP.nonnegativity_constraint
PolyJuMP.recover_solutions
PolyJuMP.MultiplierMaxdegree
```

SumOfSquares/Lasserre relaxation:
```@docs
SumOfSquares.Optimizer
SumOfSquares.RelaxationCertificate
```

SAGE relaxation:
```@docs
PolyJuMP.SAGE.Optimizer
```

## Facial reduction for semidefinite programs

Wrap an SDP solver with `FacialReduction.Optimizer` when the constraints force
a positive semidefinite slack onto a proper face. For example, if a PSD matrix
has a zero diagonal entry, its entire corresponding row and column must vanish.

```@example facial-reduction
using SumOfSquares
import Clarabel

model = Model(() -> FacialReduction.Optimizer(Clarabel.Optimizer))
set_silent(model)
set_optimizer_attribute(model, FacialReduction.MaxReductions(), 5)
@variable(model, X[1:2, 1:2], PSD)
@constraint(model, X[1, 1] == 0)
@objective(model, Min, X[2, 2])
optimize!(model)

value.(X)                                      # solution in original coordinates
dual(VariableInSetRef(X); result = 2)           # original PSD exposing matrix
MOI.get(model, FacialReduction.ReductionCount()) # one successful pass
MOI.get(model, FacialReduction.ReducedFace(), VariableInSetRef(X)) # spans e₂
```

The same optimizer factory can be passed to `SOSModel`. At each pass, an LP
searches for a diagonally dominant exposing matrix as in [PermenterParrilo2018](@cite).
Its rank-one generators have directions eᵢ or eᵢ ± eⱼ. A positive coefficient
therefore forces a coordinate to vanish or two coordinates to agree up to sign.
The wrapper verifies the exposing relation against the exact rational values
of the floating-point input before reducing a block. It calls the final solver
when the search finds no verified direction or reaches the pass limit. An SDP
can still lack strict feasibility when its exposing directions are outside
this search cone. A limit of zero skips the searches.

After a reduction, the wrapper appends one result with dual status
`MOI.REDUCTION_CERTIFICATE`. When all passes admit a common original exposing
vector through the recovery procedure, this result exposes the final face.
Otherwise it exposes the deepest prefix recovered in the original coordinates.
For example, if X₁₁ = 0 and X₂₂ + 4X₁₃ = 0, the first pass removes row 1 and
the second removes row 2. In the original dual, a multiplier for the second
equation produces an off-diagonal entry in row 3 with a zero diagonal, so
only the first removal can appear in a single original PSD certificate.
`ReducedFace()` still returns the final face for each native block.

Primal values use the original variables. For a dual solution, the wrapper
applies the adjoints of the face equations and adds multiples of the exposing
vectors in reverse order to recover cone membership [PermenterParrilo2018](@cite).
If this recovery fails, the wrapper reports `MOI.NO_SOLUTION` for the original
dual. For example, minimizing 2X₁₂ subject to X ⪰ 0, X₁₁ = 0 and X₂₂ = 1
attains zero, but an optimal original dual slack would have diagonal entry
zero and off-diagonal entry one in its second row.

```@docs
SumOfSquares.FacialReduction.Optimizer
SumOfSquares.FacialReduction.MaxReductions
SumOfSquares.FacialReduction.ReductionCount
SumOfSquares.FacialReduction.ReducedFace
```
