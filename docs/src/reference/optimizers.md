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
