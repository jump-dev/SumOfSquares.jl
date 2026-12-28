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

The same optimizer factory works with `SOSModel`. At each face the default
search tries diagonal dominance (DD) first. If it finds no verified direction,
it tries scaled diagonal dominance (SDD). To start directly with SDD, or
search the entire PSD cone, select the cone type when constructing the wrapper
or set the optimizer attribute before the solve.

```@example facial-reduction
const DD = SumOfSquares.DiagonallyDominantConeTriangle
const SDD = SumOfSquares.ScaledDiagonallyDominantConeTriangle
const PSDTriangle = MOI.PositiveSemidefiniteConeTriangle

model = Model(() -> FacialReduction.Optimizer(Clarabel.Optimizer; search_cones = SDD))
set_optimizer_attribute(model, FacialReduction.SearchCones(), PSDTriangle)
# Try all three in order at each face.
set_optimizer_attribute(model, FacialReduction.SearchCones(), (DD, SDD, PSDTriangle))
get_optimizer_attribute(model, FacialReduction.SearchCones())
```

| Search | Subproblem | Directions available |
|:-------|:-----------|:---------------------|
| DD | LP | Coordinate vectors and equally weighted pairs eᵢ ± eⱼ |
| SDD | SOCP | Arbitrarily weighted pairs a eᵢ + b eⱼ |
| PSD | SDP | Arbitrary vectors, including dense ones |

These directions generate the exposing matrices by sums of outer products
[PermenterParrilo2018; Section 3.2](@cite). For example, the constraint
vᵀXv = 0 on a PSD matrix forces Xv = 0. If this is the only constraint and
v = (1, 2, 0), SDD can find the exposing ray vvᵀ. DD misses it because its
first row fails diagonal dominance. For v = (1, 2, 3), only the full PSD
search can find the ray. DD and SDD use the same SumOfSquares bridges as
Gram matrix variables. The optimizer supplied with `search_solver` must
support the selected searches. An LP-only solver can use `search_cones = DD`.

The search normalizes the total trace of the exposing blocks to one. After
finding a witness it searches for positive trace on the remaining kernel,
adding independent witnesses before counting the pass. The wrapper verifies
cone membership and the exposing equations against the exact rational values
of the input and computes the kernel in the original coordinates. A full PSD
search removes the cone approximation, but a numerical solve or rational
reconstruction can still fail, including when every exposing ray requires
irrational coefficients. When all selected searches end without a verified
direction, or the pass limit is reached, the wrapper solves the current SDP.
A limit of zero skips the searches.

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
SumOfSquares.FacialReduction.SearchCones
SumOfSquares.FacialReduction.ReductionCount
SumOfSquares.FacialReduction.ReducedFace
```
