export certificate_basis,
    certificate_monomials,
    gram_matrix,
    lagrangian_multipliers,
    lagrangian_generators
export NonnegPolyInnerCone, DSOSCone, SDSOSCone, SOSCone
export PSDMatrixInnerCone, SOSMatrixCone
export ConvexPolyInnerCone, SOSConvexCone

"""
    struct NonnegPolyInnerCone{MCT <: MOI.AbstractVectorSet}
    end

Inner approximation of the cone of nonnegative polynomials defined by the set
of polynomials of the form
```julia
X^\\top Q X
```
where `X` is a vector of monomials and `Q` is a symmetric matrix that belongs to
the cone `psd_inner`.
"""
struct NonnegPolyInnerCone{MCT<:MOI.AbstractVectorSet} <: SOSLikeCone end
matrix_cone_type(::Type{NonnegPolyInnerCone{MCT}}) where {MCT} = MCT

_wrap(::MIME"text/plain", s) = s
_wrap(::MIME"text/latex", s) = "\\text{ " * s * "}"

"""
    const SOSCone = NonnegPolyInnerCone{MOI.PositiveSemidefiniteConeTriangle}

Sum-of-squares cone; see [`NonnegPolyInnerCone`](@ref).
"""
const SOSCone = NonnegPolyInnerCone{MOI.PositiveSemidefiniteConeTriangle}
function JuMP.in_set_string(print_mode::MIME, ::SOSCone)
    return _wrap(print_mode, "is SOS")
end

"""
    const SDSOSCone = NonnegPolyInnerCone{ScaledDiagonallyDominantConeTriangle}

Scaled-diagonally-dominant-sum-of-squares cone; see [Ahmadi2017; Definition 2](@cite) and
[`NonnegPolyInnerCone`](@ref).
"""
const SDSOSCone = NonnegPolyInnerCone{ScaledDiagonallyDominantConeTriangle}
function JuMP.in_set_string(print_mode::MIME, ::SDSOSCone)
    return _wrap(print_mode, "is SDSOS")
end

"""
    const DSOSCone = NonnegPolyInnerCone{DiagonallyDominantConeTriangle}

Diagonally-dominant-sum-of-squares cone; see [Ahmadi2017; Definition 2](@cite) and
[`NonnegPolyInnerCone`](@ref).
"""
const DSOSCone = NonnegPolyInnerCone{DiagonallyDominantConeTriangle}
function JuMP.in_set_string(print_mode::MIME, ::DSOSCone)
    return _wrap(print_mode, "is DSOS")
end

function JuMP.reshape_set(set::SOSPolynomialSet, ::PolyJuMP.PolynomialShape)
    return Certificate.cone(set.certificate)
end

function default_ideal_certificate(
    domain::AbstractAlgebraicSet,
    gram_basis::SA.ImplicitBasis,
    zero_basis,
    cone,
    maxdegree,
    newton_polytope,
)
    truncated = PolyJuMP.truncated_domain(domain, maxdegree)
    if newton_polytope !== nothing &&
       !isnothing(Certificate._truncated_ideal(truncated, maxdegree))
        # The multipliers of the equalities are bounded by the degree of the
        # truncation, or by `maxdegree` if the Gröbner basis is known, so the
        # Newton polytope reduction needs `maxdegree`
        return Certificate.Newton(
            cone,
            gram_basis,
            zero_basis,
            newton_polytope,
            maxdegree,
        )
    else
        return Certificate.MaxDegree(cone, gram_basis, zero_basis, maxdegree)
    end
end

# Whether the equalities of `domain` are truncated, either by the user with
# `SemialgebraicSets.truncated` or by `PolyJuMP.truncated_domain` because their
# Gröbner basis is not known.
_truncated(::AbstractAlgebraicSet) = false

function _truncated(domain::AlgebraicSet)
    return !SemialgebraicSets.is_gröbner_basis(SemialgebraicSets.ideal(domain))
end

_truncated(::SemialgebraicSets.TruncatedAlgebraicSet) = true
function default_ideal_certificate(
    ::FixedVariablesSet,
    gram_basis::SA.ImplicitBasis,
    zero_basis,
    cone,
    maxdegree,
    newton_polytope,
)
    return Certificate.Remainder(
        Certificate.Newton(cone, gram_basis, zero_basis, newton_polytope),
    )
end
function default_ideal_certificate(
    ::FullSpace,
    gram_basis::SA.ImplicitBasis,
    zero_basis,
    cone,
    maxdegree,
    newton_polytope,
)
    if newton_polytope === nothing
        return Certificate.MaxDegree(cone, gram_basis, zero_basis, maxdegree)
    else
        return Certificate.Newton(
            cone,
            gram_basis,
            zero_basis,
            newton_polytope,
            maxdegree,
        )
    end
end

function default_ideal_certificate(
    ::AbstractAlgebraicSet,
    gram_basis::SA.ExplicitBasis,
    zero_basis,
    cone,
    args...,
)
    return Certificate.FixedBasis(cone, gram_basis, zero_basis)
end
function default_ideal_certificate(
    domain::AbstractAlgebraicSet,
    ::Certificate.Sparsity.NoPattern,
    args...,
)
    return default_ideal_certificate(domain, args...)
end
function default_ideal_certificate(
    ::AbstractAlgebraicSet,
    sparsity::Certificate.Sparsity.Pattern,
    args...,
)
    return Certificate.Sparsity.Ideal(sparsity, args...)
end

function default_ideal_certificate(
    domain::AbstractAlgebraicSet,
    ::Nothing,
    args...,
)
    return default_ideal_certificate(domain, args...)
end
function default_ideal_certificate(
    domain::AbstractAlgebraicSet,
    symmetry::Certificate.Symmetry.Pattern,
    args...,
)
    return Certificate.Symmetry.Ideal(
        symmetry,
        default_ideal_certificate(domain, args...),
    )
end

function default_ideal_certificate(
    domain::AbstractAlgebraicSet,
    newton_of_remainder::Bool,
    symmetry,
    sparsity,
    gram_basis,
    zero_basis,
    cone,
    maxdegree,
    newton_polytope,
)
    if !newton_of_remainder
        return default_ideal_certificate(
            domain,
            symmetry,
            sparsity,
            gram_basis,
            zero_basis,
            cone,
            maxdegree,
            newton_polytope,
        )
    end
    if _truncated(domain)
        throw(
            ArgumentError(
                "`newton_of_remainder` requires the Gröbner basis of the equalities, compute it with `SemialgebraicSets.compute_gröbner_basis!(SemialgebraicSets.ideal(domain))`.",
            ),
        )
    end
    c = default_ideal_certificate(
        domain,
        symmetry,
        sparsity,
        gram_basis,
        zero_basis,
        cone,
        nothing,
        newton_polytope,
    )
    if c isa Certificate.Remainder
        return c
    end
    return Certificate.Remainder(c)
end

# The degree is bounded by the Newton polytope of the remainder
function default_ideal_certificate(
    ::AbstractAlgebraicSet,
    gram_basis::SA.ImplicitBasis,
    zero_basis,
    cone,
    ::Nothing,
    newton_polytope,
)
    return Certificate.Newton(cone, gram_basis, zero_basis, newton_polytope)
end

function default_ideal_certificate(domain::BasicSemialgebraicSet, args...)
    return default_ideal_certificate(
        SemialgebraicSets.algebraic_set(domain),
        args...,
    )
end

function default_certificate(
    ::AbstractAlgebraicSet,
    sparsity,
    ideal_certificate,
    cone,
    gram_basis,
    zero_basis,
    maxdegree,
    newton_polytope,
)
    return ideal_certificate
end
function default_certificate(
    ::BasicSemialgebraicSet,
    sparsity::Certificate.Sparsity.VariableMonomial,
    ideal_certificate::Certificate.Sparsity.Ideal,
    cone,
    gram_basis,
    zero_basis,
    maxdegree,
    newton_polytope,
)
    certificate = ideal_certificate.certificate
    return Certificate.Sparsity.Preorder(
        sparsity,
        Certificate.Putinar(certificate, certificate, maxdegree),
    )
end

function default_certificate(
    domain::BasicSemialgebraicSet,
    sparsity::Certificate.Sparsity.Pattern,
    ideal_certificate::Certificate.Sparsity.Ideal,
    cone,
    gram_basis,
    zero_basis,
    maxdegree,
    newton_polytope,
)
    nonsparse = default_certificate(
        domain,
        Certificate.Sparsity.NoPattern(),
        ideal_certificate.certificate,
        cone,
        gram_basis,
        zero_basis,
        maxdegree,
        newton_polytope,
    )
    return Certificate.Sparsity.Preorder(sparsity, nonsparse)
end
function default_certificate(
    domain::BasicSemialgebraicSet,
    ::Certificate.Sparsity.NoPattern,
    ideal_certificate,
    cone,
    gram_basis,
    zero_basis,
    maxdegree,
    newton_polytope,
)
    # We could take `multipliers_certificate = ideal_certificate` here but
    # that wouldn't work if `ideal_certificate` is `Remainder`,
    # `Sparseity.Ideal` or `Symmetry.Ideal`
    multipliers_certificate = default_ideal_certificate(
        SemialgebraicSets.algebraic_set(domain),
        gram_basis,
        zero_basis,
        cone,
        maxdegree,
        newton_polytope,
    )
    if multipliers_certificate isa Certificate.Remainder
        # TODO not supported yet so we drop the `Remainder` part
        multipliers_certificate = multipliers_certificate.gram_certificate
    end
    return Certificate.Putinar(
        multipliers_certificate,
        ideal_certificate,
        maxdegree,
    )
end

function JuMP.moi_set(
    cone::SOSLikeCone,
    basis::SA.ExplicitBasis,
    gram_basis::SA.AbstractBasis,
    zero_basis::SA.AbstractBasis;
    domain::AbstractSemialgebraicSet = FullSpace(),
    newton_polytope::Union{Nothing,Tuple} = tuple(),
    maxdegree::Int = PolyJuMP.default_maxdegree(basis, domain),
    sparsity::Certificate.Sparsity.Pattern = Certificate.Sparsity.NoPattern(),
    symmetry::Union{Nothing,Certificate.Symmetry.Pattern} = nothing,
    newton_of_remainder::Bool = false,
    ideal_certificate = default_ideal_certificate(
        domain,
        newton_of_remainder,
        symmetry,
        sparsity,
        gram_basis,
        zero_basis,
        cone,
        maxdegree,
        newton_polytope,
    ),
    certificate = identity,
)
    if !(certificate isa Certificate.AbstractCertificate)
        certificate = certificate(
            default_certificate(
                domain,
                sparsity,
                ideal_certificate,
                cone,
                gram_basis,
                zero_basis,
                maxdegree,
                newton_polytope,
            ),
        )
    end
    domain = PolyJuMP.truncated_domain(domain, maxdegree)
    domain, certificate =
        Certificate.prepare_certificate(domain, certificate, maxdegree)
    return SOSPolynomialSet(domain, basis, certificate)
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    ::Type{EmptyCone},
)
    return Tuple{Type,Type}[(
        Bridges.Constraint.EmptyBridge,
        PolyJuMP.coefficient_type_or_float(F),
    )]
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    ::Type{PositiveSemidefinite2x2ConeTriangle},
)
    return Tuple{Type,Type}[(
        Bridges.Constraint.PositiveSemidefinite2x2Bridge,
        PolyJuMP.coefficient_type_or_float(F),
    )]
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    ::Type{<:DiagonallyDominantConeTriangle},
)
    return Tuple{Type,Type}[(
        Bridges.Constraint.DiagonallyDominantBridge,
        PolyJuMP.coefficient_type_or_float(F),
    )]
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    ::Type{<:ScaledDiagonallyDominantConeTriangle},
) # Needed so that `Variable.ScaledDiagonallyDominantBridge` is added as well
    bridge = if F == MOI.VectorOfVariables
        MOI.Bridges.Constraint.VectorFunctionizeBridge
    else
        MOI.Bridges.Constraint.VectorSlackBridge
    end
    return Tuple{Type,Type}[(bridge, PolyJuMP.coefficient_type_or_float(F))]
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    ::Type{<:WeightedSOSCone},
) # Needed so that `Variable.KernelBridge` is added as well
    bridge = if F == MOI.VectorOfVariables
        MOI.Bridges.Constraint.VectorFunctionizeBridge
    else
        MOI.Bridges.Constraint.VectorSlackBridge
    end
    return Tuple{Type,Type}[(bridge, PolyJuMP.coefficient_type_or_float(F))]
end

function _bridge_coefficient_type(
    T::Type,
    ::Type{SOSPolynomialSet{S,B,C}},
) where {S,B,C}
    return _complex(T, matrix_cone_type(C))
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    S::Type{<:SOSPolynomialSet{<:AbstractAlgebraicSet}},
)
    return Tuple{Type,Type}[(
        Bridges.Constraint.SOSPolynomialBridge,
        _bridge_coefficient_type(PolyJuMP.coefficient_type_or_float(F), S),
    )]
end

function PolyJuMP.bridges(
    F::Type{<:MOI.AbstractVectorFunction},
    S::Type{<:SOSPolynomialSet{<:BasicSemialgebraicSet}},
)
    return Tuple{Type,Type}[(
        Bridges.Constraint.SOSPolynomialInSemialgebraicSetBridge,
        _bridge_coefficient_type(PolyJuMP.coefficient_type_or_float(F), S),
    )]
end

# Syntax: `@constraint(model, a >= b, SOSCone())`
function JuMP.build_constraint(
    _error::Function,
    f,
    ::JuMP.Nonnegatives,
    extra::SOSLikeCone;
    kws...,
)
    return build_constraint(_error, f, extra; kws...)
end

# The coefficients of the constraint are kept as is (numbers stay numbers) and
# converted to the value type of the model in `JuMP.model_convert`, like JuMP
# does for the coefficients of affine and quadratic constraints. The only thing
# we cannot leave to `model_convert` is the promotion of real coefficients to
# complex when a Hermitian SOS cone is used, since that depends on the cone.
function _complex_coefficients(coefs::Vector{F}, ::Type{S}) where {F<:Number,S}
    G = _bridge_coefficient_type(F, S)
    return G === F ? coefs : convert(Vector{G}, coefs)
end
function _complex_coefficients(
    coefs::Vector{F},
    ::Type{S},
) where {F<:JuMP.AbstractJuMPScalar,S}
    # A JuMP scalar already carries the value type of the model.
    VT = JuMP.value_type(JuMP.variable_ref_type(F))
    G = _bridge_coefficient_type(VT, S)
    G === VT && return coefs
    V = JuMP.variable_ref_type(F)
    return convert(Vector{JuMP.GenericAffExpr{G,V}}, coefs)
end

function _default_basis(
    coeffs,
    basis::SA.ExplicitBasis,
    gram_basis::SA.AbstractBasis,
)
    return coeffs, basis
end

function _default_basis(
    p::SA.AbstractCoefficients,
    basis::SA.ImplicitBasis,
    gram_basis::SA.AbstractBasis,
)
    return _default_basis(
        collect(SA.values(p)),
        SA.sub_basis(basis, collect(SA.keys(p))),
        gram_basis,
    )
end

function _default_gram_basis(b::SA.AbstractBasis, ::Nothing)
    return MB.implicit_basis(b)
end

function _default_gram_basis(b::SA.AbstractBasis, ::Type{B}) where {B}
    return MB.FullBasis{B}(MP.variables(b))
end

function _default_gram_basis(_, basis::SA.AbstractBasis)
    return basis
end

function _default_basis(a::SA.AlgebraElement, basis)
    b = SA.basis(a)
    gram = _default_gram_basis(b, basis)
    return _default_basis(SA.coeffs(a), b, gram)..., gram
end

function _default_basis(p::MP.AbstractTermLike, basis)
    return _default_basis(MP.polynomial(p), basis)
end

_default_zero_basis(basis, ::Nothing) = MB.implicit_basis(basis)
function _default_zero_basis(basis, nodes::MB.AbstractNodes)
    return MB.ImplicitLagrangeBasis(MP.variables(basis), nodes)
end

function SA.promote_bases(
    domain::AbstractSemialgebraicSet,
    p::AbstractDecomposition,
)
    return SA.promote_bases(domain, MP.polynomial(p))
end

# `JuMP.build_constraint` does not have access to the model so it does not know
# the value type of the `GenericModel`. As JuMP allows the function of a
# `VectorConstraint` to be a vector of numbers (and not only of JuMP scalars),
# we keep the coefficients of the polynomial as is and let `JuMP.model_convert`
# convert them (and the bridge coefficient types) to the value type of the model,
# like JuMP does for the coefficients of affine and quadratic constraints.
function JuMP.build_constraint(
    _error::Function,
    p,
    cone::SOSLikeCone;
    basis = nothing,
    zero_basis = nothing,
    domain::AbstractSemialgebraicSet = FullSpace(),
    kws...,
)
    domain, p = SA.promote_bases(domain, p)
    coefs, basis, gram_basis = _default_basis(p, basis)
    set = JuMP.moi_set(
        cone,
        basis,
        gram_basis,
        _default_zero_basis(gram_basis, zero_basis);
        domain,
        kws...,
    )
    coefs = _complex_coefficients(PolyJuMP._vec(coefs), typeof(set))
    return PolyJuMP.bridgeable(
        JuMP.VectorConstraint(coefs, set, PolyJuMP.PolynomialShape(basis)),
        _moi_function_type(typeof(coefs)),
        typeof(set),
    )
end

# `JuMP.moi_function_type` is not defined for a vector of numbers since JuMP
# always converts the coefficients to JuMP scalars in `model_convert` before
# calling it. We keep the coefficients as numbers until `model_convert` so we
# need the function type before that conversion: a vector of numbers becomes a
# constant `VectorAffineFunction`.
function _moi_function_type(::Type{<:Vector{T}}) where {T<:Number}
    return MOI.VectorAffineFunction{T}
end
_moi_function_type(::Type{V}) where {V} = JuMP.moi_function_type(V)

struct ValueNotSupported <: Exception end
function Base.showerror(io::IO, ::ValueNotSupported)
    return print(
        io,
        "`value` is no supported for Sum-of-Squares constraints, use",
        " `gram_matrix` instead.",
    )
end

struct DualNotSupported <: Exception end
function Base.showerror(io::IO, ::DualNotSupported)
    return print(
        io,
        "`dual` is no supported for Sum-of-Squares constraints in a",
        " domain, use `moment_matrix` instead.",
    )
end

"""
    gram_matrix(cref::JuMP.ConstraintRef)

Return the [`GramMatrixAttribute`](@ref) of `cref`.
"""
function gram_matrix(cref::JuMP.ConstraintRef)
    return MOI.get(cref.model, GramMatrixAttribute(), cref)
end

"""
    sos_decomposition(cref::JuMP.ConstraintRef)

Return the [`SOSDecompositionAttribute`](@ref) of `cref`.
"""
function sos_decomposition(
    cref::JuMP.ConstraintRef,
    ranktol::Real = 0.0,
    dec::MultivariateMoments.LowRankLDLTAlgorithm = SVDLDLT(),
)
    return MOI.get(cref.model, SOSDecompositionAttribute(; ranktol, dec), cref)
end

"""
    sos_decomposition(cref::JuMP.ConstraintRef, K<:AbstractBasicSemialgebraicSet)

Return the SOS decomposition on the constraint's domain `K`, using the actual
preorder generators and any equalities introduced by its certificate.
"""
function sos_decomposition(
    cref::JuMP.ConstraintRef,
    K::AbstractBasicSemialgebraicSet,
    args...,
)
    lm = SOSDecomposition.(lagrangian_multipliers(cref), args...)
    gm = sos_decomposition(cref, args...)
    set = JuMP.constraint_object(cref).set
    domain = BasicSemialgebraicSet(
        algebraic_set(set.domain),
        lagrangian_generators(cref),
    )
    return SOSDecompositionWithDomain(gm, lm, domain)
end

"""
    moment_matrix(cref::JuMP.ConstraintRef)

Return the [`MomentMatrixAttribute`](@ref) of `cref`.
"""
function MultivariateMoments.moment_matrix(cref::JuMP.ConstraintRef)
    return MOI.get(cref.model, MomentMatrixAttribute(), cref)
end

# Equivalent but more efficient than `moment_matrix(cref).basis` as it does not
# need to query any result from the solver
"""
    certificate_basis(cref::JuMP.ConstraintRef)

Return the [`CertificateBasis`](@ref) of `cref`.
"""
function certificate_basis(cref::JuMP.ConstraintRef)
    return MOI.get(cref.model, CertificateBasis(), cref)
end

"""
    certificate_monomials(cref::JuMP.ConstraintRef)

Return the monomials of [`certificate_basis`](@ref). If the basis if not
`MultivariateBases.SubBasis`, an error is thrown.
"""
function certificate_monomials(cref::JuMP.ConstraintRef)
    return basis_monomials(certificate_basis(cref))
end
basis_monomials(basis::MB.SubBasis) = keys_as_monomials(basis)
function basis_monomials(basis::SA.AbstractBasis)
    return error(
        "`certificate_monomials` is not supported with `$(typeof(basis))`, use `certificate_basis` instead.",
    )
end

"""
    lagrangian_generators(cref::JuMP.ConstraintRef)

Return the polynomial multiplying each Gram matrix in
[`lagrangian_multipliers`](@ref), in certificate order. A custom preorder
can use products of the input inequalities.
"""
function lagrangian_generators(cref::JuMP.ConstraintRef)
    c = JuMP.constraint_object(cref)
    set = c.set
    if set.certificate isa
       Union{Certificate.Putinar,Sparsity.Preorder{<:Any,<:Certificate.Putinar}}
        return copy(inequalities(set.domain))
    end
    coefficients = MOI.Utilities.scalarize(JuMP.moi_function(c.func))
    p = Bridges.Constraint._poly(coefficients, set.basis)
    domain = Certificate.preprocessed_domain(set.certificate, set.domain, p)
    return [
        Certificate.generator(set.certificate, i, domain) for
        i in Certificate.preorder_indices(set.certificate, domain)
    ]
end

"""
    lagrangian_multipliers(cref::JuMP.ConstraintRef)

Return the [`LagrangianMultipliers`](@ref) of `cref`.
"""
function lagrangian_multipliers(cref::JuMP.ConstraintRef)
    return MOI.get(cref.model, LagrangianMultipliers(), cref)
end

"""
    struct PSDMatrixInnerCone{MCT <: MOI.AbstractVectorSet} <: PolyJuMP.PolynomialSet
    end

Inner approximation of the cone of polynomial matrices `P(x)` that are positive
semidefinite for any `x` defined by the set of ``n \\times n`` polynomial
matrices such that the polynomial ``y^\\top P(x) y`` belongs to
`NonnegPolyInnerCone{MCT}` where `y` is a vector of ``n`` auxiliary polynomial
variables.
"""
struct PSDMatrixInnerCone{MCT<:MOI.AbstractVectorSet} <: PolyJuMP.PolynomialSet end

"""
    const SOSMatrixCone = PSDMatrixInnerCone{MOI.PositiveSemidefiniteConeTriangle}

Sum-of-squares matrices cone; see [Blekherman2012; Section 3.3.2](@cite) and
[`PSDMatrixInnerCone`](@ref).
"""
const SOSMatrixCone = PSDMatrixInnerCone{MOI.PositiveSemidefiniteConeTriangle}

function JuMP.build_constraint(
    _error::Function,
    P::AbstractMatrix{<:_AE_APL},
    ::PSDMatrixInnerCone{MCT};
    newton_polytope::Tuple = tuple(),
    kws...,
) where {MCT}
    n = LinearAlgebra.checksquare(P)
    if !issymmetric(P)
        _error("The polynomial matrix constrained to be SOS must be symmetric.")
    end
    y = [MP.similar_variable(eltype(P), gensym()) for i in 1:n]
    p = dot(y, P * y)
    # TODO Newton_polytope=(y,) may not be the best idea if exact newton
    #      polytope computation is used.
    #      See "Sum-of-Squares Matrices" notebook
    return JuMP.build_constraint(
        _error,
        p,
        NonnegPolyInnerCone{MCT}();
        newton_polytope = (y, newton_polytope...),
        kws...,
    )
end

"""
    struct ConvexPolyInnerCone{MCT} <: PolyJuMP.PolynomialSet end

Inner approximation of the set of convex polynomials defined by the set of
polynomials such that their hessian belongs to to the set
`PSDMatrixInnerCone{MCT}()`
"""
struct ConvexPolyInnerCone{MCT} <: PolyJuMP.PolynomialSet end

"""
    const SOSConvexCone = ConvexPolyInnerCone{MOI.PositiveSemidefiniteConeTriangle}

Sum-of-squares convex polynomials cone; see [Blekherman2012; Section 3.3.3](@cite) and
[`ConvexPolyInnerCone`](@ref).
"""
const SOSConvexCone = ConvexPolyInnerCone{MOI.PositiveSemidefiniteConeTriangle}

function JuMP.build_constraint(
    _error::Function,
    p::_AE_APL,
    ::ConvexPolyInnerCone{MCT};
    kws...,
) where {MCT}
    hessian = MP.differentiate(p, MP.variables(p), 2)
    return JuMP.build_constraint(
        _error,
        hessian,
        PSDMatrixInnerCone{MCT}();
        kws...,
    )
end
