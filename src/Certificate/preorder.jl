#########################
# Preorder certificates #
#########################

abstract type AbstractPreorderCertificate <: AbstractCertificate end

"""
    struct Putinar{
        MC<:AbstractIdealCertificate,
        IC<:AbstractIdealCertificate,
    } <: AbstractPreorderCertificate
        multipliers_certificate::MC
        ideal_certificate::IC
        maxdegree::Int
    end

The `Putinar` certificate ensures the nonnegativity of `p(x)` for all `x` such that
`g_i(x) >= 0` and `h_i(x) = 0` by exhibiting Sum-of-Squares polynomials `σ_i(x)`
such that `p(x) - ∑ σ_i(x) g_i(x)` is guaranteed to be nonnegativity for all `x`
such that `h_i(x) = 0`.
The polynomials `σ_i(x)` are search over `cone` with a basis of type `basis` such that
the degree of `σ_i(x) g_i(x)` does not exceed `maxdegree`.
"""
struct Putinar{MC<:AbstractIdealCertificate,IC<:AbstractIdealCertificate} <:
       AbstractPreorderCertificate
    multipliers_certificate::MC
    ideal_certificate::IC
    # FIXME `maxdegree` here is needed if `multipliers_certificate` is `Newton`
    #       but duplicate if `multipliers_certificate` is `MaxDegree`
    maxdegree::Int
end

cone(certificate::Putinar) = cone(certificate.multipliers_certificate)

# SemialgebraicSets.FullSpace does not implement MP.variables so we need this
# It would be cleaner to make FullSpace have a list of variables though
struct WithVariables{S,V}
    inner::S
    variables::V
end

function MP.variables(v::WithVariables)
    return v.variables
end
SA.basis(v::WithVariables) = SA.basis(v.inner)
MB.explicit_basis(v::WithVariables) = MB.explicit_basis(v.inner)
_algebra_element(v::WithVariables) = v.inner
_algebra_element(a::SA.AlgebraElement) = a

struct WithFixedBases{S,B}
    inner::S
    bases::Vector{B}
end

function with_variables(p::MP.AbstractPolynomialLike, ::FullSpace)
    return WithVariables(p, MP.variables(p))
end

function with_variables(p::MP.AbstractPolynomialLike, domain)
    _, q = SA.promote_bases(domain, p)
    return WithVariables(q, MP.variables(q))
end

function with_variables(domain, p::WithVariables)
    return with_variables(domain, p.inner)
end

function with_variables(domain, p)
    inner, outer = SA.promote_bases(domain, p)
    return WithVariables(inner, MP.variables(outer))
end

function with_fixed_basis(
    domain,
    p,
    maxdegree,
    newton::AbstractNewtonPolytopeApproximation,
)
    v = with_variables(domain, p)
    return WithFixedBases(
        v.inner,
        half_newton_polytope(
            _algebra_element(p),
            SemialgebraicSets.inequalities(v.inner),
            v.variables,
            maxdegree,
            newton,
            _truncated_ideal(
                v.inner,
                max(maxdegree, _maxdegree(_algebra_element(p), v.variables)),
            ),
        )[2],
    )
end

function preprocessed_domain(
    ::Putinar{<:MaxDegree},
    domain::BasicSemialgebraicSet,
    p,
)
    return with_variables(domain, p)
end

function preprocessed_domain(
    certificate::Putinar{<:Newton},
    domain::BasicSemialgebraicSet,
    p,
)
    return with_fixed_basis(
        domain,
        p,
        certificate.maxdegree,
        certificate.multipliers_certificate.newton,
    )
end

function preorder_indices(
    ::Putinar,
    domain::Union{WithVariables,WithFixedBases},
)
    return map(PreorderIndex, eachindex(domain.inner.p))
end

multiplier_maxdegree(maxdegree, q) = maxdegree - MP.maxdegree(q)
function multiplier_basis(
    certificate::Putinar{<:MaxDegree},
    index::PreorderIndex,
    domain::WithVariables,
)
    q = domain.inner.p[index.value]
    return maxdegree_gram_basis(
        certificate.multipliers_certificate.gram_basis,
        MP.variables(domain),
        # FIXME we ignore `certificate.multipliers_certificate.maxdegree` as it should be the same anyway
        multiplier_maxdegree(certificate.maxdegree, q),
        domain.inner,
    )
end
function multiplier_basis(
    ::Putinar{<:Newton},
    index::PreorderIndex,
    domain::WithFixedBases,
)
    return domain.bases[index.value]
end
function multiplier_basis_type(::Type{<:Putinar{MC}}, ::Type) where {MC}
    return MA.promote_operation(gram_basis, MC)
end

function generator(
    ::Putinar,
    index::PreorderIndex,
    domain::Union{WithVariables,WithFixedBases},
)
    return domain.inner.p[index.value]
end

ideal_certificate(certificate::Putinar) = certificate.ideal_certificate
ideal_certificate(::Type{<:Putinar{MC,IC}}) where {MC,IC} = IC

function SumOfSquares.matrix_cone_type(::Type{<:Putinar{MC}}) where {MC}
    return SumOfSquares.matrix_cone_type(MC)
end

# A joint sparsity computation can prescribe the residual Gram blocks before
# the bridge introduces the inequality multipliers.
ideal_certificate(certificate, processed) = ideal_certificate(certificate)

"""
    IntervalProducts(certificate; select = Returns(true))

Wrap a preorder certificate to use one SOS multiplier on the product of
each pair of affine inequalities with opposite linear parts and compatible
bounds selected by the predicate `select(g)` on each factor. For example,
`p - l ≥ 0` and `u - p ≥ 0` become the single generator `(p - l) * (u - p)`
when `l < u`. Each inequality is used at most once, in input order.
A singleton interval contributes its affine equality to the ideal.
Unpaired inequalities retain their individual multipliers.
A domain with only equalities keeps its ideal certificate.

Use `certificate = Certificate.IntervalProducts` with `SumOfSquares.Optimizer`
or on an SOS constraint to wrap its default certificate, including sparsity.
The resulting multiplier list follows the generator order with each product
at its first factor's position. The original polynomial model keeps its bounds.
"""
struct IntervalProducts{C<:AbstractPreorderCertificate,F} <:
       AbstractPreorderCertificate
    inner::C
    select::F
end
function IntervalProducts(
    cert::AbstractPreorderCertificate;
    select = Returns(true),
)
    return IntervalProducts(cert, select)
end
IntervalProducts(cert::AbstractIdealCertificate; select = Returns(true)) = cert

function _interval_products(gs::AbstractVector{P}, select) where {P}
    fixed = P[]
    generators = copy(gs)
    keep = trues(length(gs))
    pending = Dict{P,Vector{Int}}()
    for (i, g) in enumerate(gs)
        if MP.maxdegree(g) != 1 || !select(g)
            continue
        end
        c = MP.coefficient(g, MP.constant_monomial(g))
        linear = g - c
        mates = get(pending, -linear, nothing)
        if !isnothing(mates)
            # If g + h is a negative constant, the original bounds conflict;
            # their product alone would describe a nonempty interval.
            k = findfirst(mates) do j
                return c >= -MP.coefficient(gs[j], MP.constant_monomial(gs[j]))
            end
            if !isnothing(k)
                j = mates[k]
                if g == -gs[j]
                    push!(fixed, gs[j])
                    keep[j] = false
                else
                    generators[j] = gs[j] * g
                end
                keep[i] = false
                deleteat!(mates, k)
                continue
            end
        end
        push!(get!(Vector{Int}, pending, linear), i)
    end
    return generators[keep], fixed
end

# Some selections also change the equality ideal, e.g. a singleton interval.
# Resolve them before the bridges choose their types and sparse Gram bases.
prepare_certificate(domain, certificate, _) = domain, certificate

function _add_interval_equalities(V, fixed, degree)
    return intersect(V, algebraic_set(fixed))
end
function _add_interval_equalities(::FullSpace, fixed, degree)
    return SemialgebraicSets.truncated(algebraic_set(fixed), degree)
end
function _add_interval_equalities(
    V::SemialgebraicSets.TruncatedAlgebraicSet,
    fixed,
    degree,
)
    return SemialgebraicSets.truncated(
        intersect(V.set, algebraic_set(fixed)),
        V.maxdegree,
    )
end

function prepare_certificate(
    domain::BasicSemialgebraicSet,
    c::IntervalProducts,
    degree,
)
    generators, fixed = _interval_products(inequalities(domain), c.select)
    V =
        isempty(fixed) ? domain.V :
        _add_interval_equalities(domain.V, fixed, degree)
    return prepare_certificate(
        BasicSemialgebraicSet(V, generators),
        c.inner,
        degree,
    )
end
