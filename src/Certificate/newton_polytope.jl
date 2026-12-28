abstract type AbstractNewtonPolytopeApproximation end

# `maxdegree` and `mindegree` on each variable separately
# and on each group of variable.
struct NewtonDegreeBounds{NPT} <: AbstractNewtonPolytopeApproximation
    variable_groups::NPT
end

# Filters out points ouside the Newton polytope from the
# outer approximation given by `outer_approximation`.
struct NewtonFilter{N<:AbstractNewtonPolytopeApproximation} <:
       AbstractNewtonPolytopeApproximation
    outer_approximation::N
end

struct DegreeBounds{M}
    mindegree::Int
    maxdegree::Int
    variablewise_mindegree::M
    variablewise_maxdegree::M
end

function __chip(cur, i, vars, exps, n, op)
    if n > 0
        exp = min(exps[i], n)
        next = iszero(exp) ? cur : op(cur, vars[i]^exp)
        return __chip(next, i + 1, vars, exps, n - exp, op)
    else
        return cur
    end
end
function _chip(mono, n)
    vars = MP.variables(mono)
    exps = MP.exponents(mono)
    if n < 0
        vars = reverse(vars)
        exps = reverse(exps)
        op(a, b) = b * a
    else
        op = *
    end
    return __chip(MP.constant_monomial(mono), 1, vars, exps, abs(n), op)
end

function _is_hermitian_square(mono)
    d = MP.degree(mono)
    if isodd(d)
        return false
    end
    n = div(d, 2)
    return adjoint(_chip(mono, n)) == _chip(mono, -n)
end

# TODO add to MP
function _map_powers(f, mono)
    exps = map(f, MP.powers(mono))
    return _monomial(MP.variables(mono), exps)
end
function _map_exponents(f, mono)
    exps = map(f, MP.exponents(mono))
    return _monomial(MP.variables(mono), exps)
end

_min_half(d::Integer) = cld(d, 2)
_max_half(d::Integer) = fld(d, 2)
_half(::Nothing) = nothing
function _half(d::DegreeBounds)
    return DegreeBounds(
        _min_half(d.mindegree),
        _max_half(d.maxdegree),
        _map_exponents(_min_half, d.variablewise_mindegree),
        _map_exponents(_max_half, d.variablewise_maxdegree),
    )
end

function min_degree(p::SA.AlgebraElement, v)
    return mapreduce(Base.Fix2(min_degree, v), min, SA.supp(p))
end
function min_degree(p::MB.BasisElement{B}, v) where {B}
    if _is_monomial_basis(B)
        return MP.degree(MP.monomial(p), v)
    else
        error("TODO $B")
    end
end

function _monomial(vars, exps)
    if any(Base.Fix2(isless, 0), exps)
        return
    end
    return prod(vars .^ exps)
end

function max_degree(p::SA.AlgebraElement, v)
    return mapreduce(Base.Fix2(max_degree, v), max, SA.supp(p))
end
max_degree(p::MB.BasisElement, v) = MP.degree(MP.monomial(p), v)

function min_shift(d, shift)
    return max(0, d - shift)
end

function minus_shift(
    deg,
    mono::MP.AbstractMonomial,
    p::SA.AlgebraElement,
    shift,
)
    return _map_powers(mono) do (v, d)
        return shift(d, deg(p, v))
    end
end

function minus_shift(d::DegreeBounds, p::SA.AlgebraElement)
    var_mindegree =
        minus_shift(min_degree, d.variablewise_mindegree, p, min_shift)
    var_maxdegree = minus_shift(max_degree, d.variablewise_maxdegree, p, -)
    if isnothing(var_maxdegree)
        return
    end
    vars = MP.variables(d.variablewise_maxdegree)
    return DegreeBounds(
        min_shift(d.mindegree, _mindegree(p, vars)),
        d.maxdegree - _maxdegree(p, vars),
        var_mindegree,
        var_maxdegree,
    )
end

function _combine_sign(a, b)
    if ismissing(a) || ismissing(b)
        return missing
    else
        return a == b ? a : missing
    end
end

_sign(a::Number) = sign(a)
# Can be for instance a JuMP or MOI function so the sign can be anything
_sign(_) = missing

function deg_sign(deg, p, d)
    sgn = nothing
    for (k, v) in SA.nonzero_pairs(SA.coeffs(p))
        if deg(SA.basis(p)[k]) == d
            s = _sign(v)
            if isnothing(sgn)
                sgn = s
            else
                sgn = _combine_sign(sgn, s)
            end
        end
    end
    return sgn
end

function deg_sign(deg, p)
    d = deg(p)
    return d, deg_sign(deg, p, d)
end

function _interval(a, b)
    if a < b
        return a:b
    else
        return b:a
    end
end

function _gram_shift_min(d_g, d_s, g::SA.AlgebraElement)
    if _is_monomial_basis(typeof(g))
        return d_g + 2minimum(d_s)
    else
        return 0
    end
end

function deg_range(deg, p, gs, gram_deg, truncation)
    d_max = min(deg(p), truncation)
    sign = deg_sign(deg, p, d_max)
    for g in gs
        d_g, sign_g = deg_sign(deg, g)
        d_s = gram_deg(g)
        if isempty(d_s) || _gram_shift_min(d_g, d_s, g) > truncation
            continue
        end
        d = d_g + 2maximum(d_s)
        if d > truncation
            d = truncation
            if mod(d_g, 2) != mod(truncation, 2)
                d -= 1
            end
        end
        # Multiply by `-1` because we move it to lhs
        # p = s_0 + sum s_i g_i -> p - sum s_i g_i = s_0
        sign_g = -sign_g
        if isnothing(sign)
            d_max = d
            sign = sign_g
        elseif d_max <= d
            if d_max == d
                sign = _combine_sign(sign, sign_g)
            else
                sign = sign_g
            end
            d_max = d
        end
    end
    if !isnothing(sign) && (ismissing(sign) || (iseven(d_max) && sign == 1))
        return true, d_max
    else
        return false, d_max - 1
    end
end

#    deg_range(deg, p, gs, gram_deg, range)
#
# Maximum value of `deg(s_0 = p - sum s_i g_i for i in eachindex(gs)) in range` where
# `s_0, s_i` are SOS and `deg(s_i) <= gram_deg(g)`.
# Note that `range` should be in increasing order.
function deg_range(deg, p, gs, gram_deg, range::UnitRange)
    d = maximum(range)
    while d in range
        ok, d = deg_range(deg, p, gs, gram_deg, d)
        if ok
            return d
        end
    end
    return
end

#_mindegree(p::MP.AbstractPolynomialLike) = MP.mindegree(p)
function _mindegree(a::SA.AlgebraElement, vars)
    return minimum(Base.Fix2(_mindegree, vars), SA.supp(a))
end
function _maxdegree(a::SA.AlgebraElement, vars)
    return maximum(Base.Fix2(_maxdegree, vars), SA.supp(a), init = 0)
end
#_mindegree(basis::MB.SubBasis{MB.Monomial}) = MP.mindegree(basis.monomials)
#_maxdegree(basis::MB.SubBasis{MB.Monomial}) = MP.maxdegree(basis.monomials)
function _mindegree(p::MB.BasisElement{B}, vars) where {B}
    if _is_monomial_basis(B)
        _sum_degree(MP.monomial(p), vars)
    else
        error("TODO $B")
    end
end
_maxdegree(p::MB.BasisElement, vars) = _sum_degree(MP.monomial(p), vars)
function _degree(mono, var::MP.AbstractVariable, comm::Bool)
    if comm
        return MP.degree(mono, var)
    else
        vars = MP.variables(mono)
        return mapreduce(
            j -> vars[j] == var ? MP.exponents(mono)[j] : 0,
            +,
            eachindex(vars),
            init = 0,
        )
    end
end
function _sum_degree(mono, vars)
    comm = MP.is_commutative(vars)
    return sum(var -> _degree(mono, var, comm), vars)
end

_is_monomial_basis(::Type{<:MB.AbstractMonomialIndexed}) = false
_is_monomial_basis(::Type{<:Union{MB.Monomial,MB.ScaledMonomial}}) = true
function _is_monomial_basis(
    ::Type{<:SA.AbstractBasis{<:MB.BasisElement{B}}},
) where {B}
    return _is_monomial_basis(B)
end
function _is_monomial_basis(::Type{A}) where {A<:SA.AlgebraElement}
    return _is_monomial_basis(MA.promote_operation(SA.basis, A))
end

# Minimum degree of a gram basis for a gram matrix `s`
# such that the minimum degree of `s * g` is at least `mindegree`.
function _multiplier_mindegree(mindegree, g::SA.AlgebraElement, vars)
    if _is_monomial_basis(typeof(g))
        return _min_half(min_shift(mindegree, _mindegree(g, vars)))
    else
        # For instance, with `Chebyshev` a square already produces
        # a monomial of degree 0 so let's just give up here
        # The Chebyshev Newton polytope of the product of polynomials
        # with Chebyshev Newton polytope `N1` and `N2` is a subset
        # of `(N1 + N2 - R_+^n) ∩ R_+^n` so we compute
        # `σ(y, cheby(N1) + cheby(N2))` as `σ(max.(y, 0), N1 + N2)`
        return 0
    end
end

# Maximum degree of a gram basis for a gram matrix `s`
# such that the maximum degree of `s * g` is at most `maxdegree`.
# Here, we assume that the degree of `*(a::MB.BasisElement, b::MB.BasisElement)`
# is bounded by the sum of the degree of `a` and `b` for any basis.
function _multiplier_maxdegree(maxdegree, g::SA.AlgebraElement, vars)
    return _max_half(maxdegree - _maxdegree(g, vars))
end

function _multiplier_deg_range(range, g::SA.AlgebraElement, vars)
    return _multiplier_mindegree(minimum(range), g, vars):_multiplier_maxdegree(
        maximum(range),
        g,
        vars,
    )
end

# Cheap approximation of the convex hull as the approximation of:
#
# z such that mindegree < sum(z) < maxdegree
# |\
# |#\ <-------- sum(z) = maxdegree
# |##\
# |\<-\-------- sum(z) = mindegree
# | \##\
# +---------
#
# and:
#
# z such that minmultideg < z < maxmultideg
# | +----+ <--- maxmultidegree
# | |####|
# | |####|
# | +----+
# | ^---------- minmultidegree
# +---------
function putinar_degree_bounds(
    p::SA.AlgebraElement,
    gs::AbstractVector{<:SA.AlgebraElement},
    vars,
    maxdegree,
)
    mindegree = 0
    # TODO homogeneous case
    degrange(g) = _multiplier_deg_range(mindegree:maxdegree, g, vars)
    minus_degrange(g) = (-).(degrange(g))
    # The multiplier will have degree `0:2fld(maxdegree - _maxdegree(g), 2)`
    mindegree = if _is_monomial_basis(typeof(p))
        d = deg_range(
            (-) ∘ Base.Fix2(_mindegree, vars),
            p,
            gs,
            minus_degrange,
            (-maxdegree):0,
        )
        isnothing(d) ? d : -d
    else
        0
    end
    if isnothing(mindegree)
        return
    end
    maxdegree =
        deg_range(Base.Fix2(_maxdegree, vars), p, gs, degrange, 0:maxdegree)
    if isnothing(maxdegree)
        return
    end
    vars_mindeg = map(vars) do v
        return if _is_monomial_basis(eltype(gs))
            -deg_range(
                (-) ∘ Base.Fix2(min_degree, v),
                p,
                gs,
                minus_degrange,
                (-maxdegree):0,
            )
        else
            0
        end
    end
    if any(isnothing, vars_mindeg)
        return
    end
    vars_maxdeg = map(vars) do v
        return deg_range(Base.Fix2(max_degree, v), p, gs, degrange, 0:maxdegree)
    end
    if any(isnothing, vars_maxdeg)
        return
    end
    @assert all(d -> d >= 0, vars_mindeg)
    @assert all(d -> d >= 0, vars_maxdeg)
    return DegreeBounds(
        mindegree,
        maxdegree,
        _monomial(vars, vars_mindeg),
        _monomial(vars, vars_maxdeg),
    )
end

function multiplier_basis(g::SA.AlgebraElement, bounds::DegreeBounds)
    return maxdegree_gram_basis(
        MB.implicit_basis(SA.basis(g)),
        _half(minus_shift(bounds, g)),
    )
end

# Cartesian product of the newton polytopes of the different parts
function _cartesian_product(bases::Vector{<:MB.SubBasis{B}}, bounds) where {B}
    monos = [MB.keys_as_monomials(b) for b in bases]
    basis = MB.SubBasis{B}(
        vec([prod(monos) for monos in Iterators.product(monos...)]),
    )
    # We know that the degree inequalities are satisfied variable-wise and
    # part-wise but for all variables together so we filter with that
    if isnothing(bounds)
        return MB.empty_basis(typeof(basis))
    else
        return MB.SubBasis{B}(
            filter(
                Base.Fix2(within_bounds, _half(bounds)),
                MB.keys_as_monomials(basis),
            ),
        )
    end
end

function half_newton_polytope(
    p::SA.AlgebraElement,
    gs::AbstractVector{<:SA.AlgebraElement},
    vars,
    maxdegree,
    newton::NewtonDegreeBounds,
)
    if !MP.is_commutative(vars)
        throw(
            ArgumentError(
                "Multipartite Newton polytope not supported with noncommutative variables.",
            ),
        )
    end
    parts = newton.variable_groups
    if !all(
        i -> all(j -> i == j || isempty(parts[i] ∩ parts[j]), eachindex(parts)),
        eachindex(parts),
    )
        throw(
            ArgumentError(
                "Parts are not disjoint in multipartite Newton polytope estimation: $parts.",
            ),
        )
    end
    # Some variables might be in no part...
    missing_vars = setdiff(vars, reduce(union, parts))
    if isempty(missing_vars)
        all_parts = parts
    else
        # in that case, create a part with the missing ones
        all_parts = (parts..., missing_vars)
    end
    if length(all_parts) == 1
        # all variables on same part, fallback to shortcut
        return half_newton_polytope(
            p,
            gs,
            vars,
            maxdegree,
            NewtonDegreeBounds(tuple()),
        )
    end
    bases = map(
        part -> half_newton_polytope(
            p,
            gs,
            part,
            maxdegree,
            NewtonDegreeBounds(tuple()),
        ),
        all_parts,
    )
    bounds = putinar_degree_bounds(p, gs, vars, maxdegree)
    return _cartesian_product([b[1] for b in bases], bounds),
    [
        _cartesian_product(
            [b[2][i] for b in bases],
            minus_shift(bounds, gs[i]),
        ) for i in eachindex(first(bases)[2])
    ]
end

function half_newton_polytope(
    p::SA.AlgebraElement,
    gs::AbstractVector{<:SA.AlgebraElement},
    vars,
    maxdegree,
    ::NewtonDegreeBounds{Tuple{}},
)
    full = MB.implicit_basis(SA.basis(p))
    if MP.is_commutative(vars)
        # TODO take `variable_groups` into account
        bounds = putinar_degree_bounds(p, gs, vars, maxdegree)
        return maxdegree_gram_basis(full, _half(bounds)),
        MB.explicit_basis_type(typeof(full))[
            multiplier_basis(g, bounds) for g in gs
        ]
    else
        if !isempty(gs)
            error(
                "Inequalities constraints not supported with noncommutative variables",
            )
        end
        # Non-commutative variables
        # We use Newton chip method of [Section 2.3, BKP16].
        #
        # [BKP16] Sabine Burgdorf, Igor Klep, and Janez Povh.
        # *Optimization of polynomials in non-commuting variables*.
        # Berlin: Springer, 2016.
        vars = unique!(sort(vars))
        bounds = _half(putinar_degree_bounds(p, gs, vars, maxdegree))
        keys = SA.key_type(full)[]
        for mono in MB.keys_as_monomials(MB.explicit_basis(p))
            if _is_hermitian_square(mono)
                for i in 1:div(MP.degree(mono), 2)
                    w = _chip(mono, -i)
                    if within_bounds(w, bounds)
                        push!(keys, full[w])
                    end
                end
            end
        end
        unique!(keys)
        basis = SA.SubBasis(full, keys)
        return basis, typeof(basis)[]
    end
end

function half_newton_polytope(
    p::SA.AlgebraElement,
    gs::AbstractVector{G},
    vars,
    maxdegree,
    filter::NewtonFilter{<:NewtonDegreeBounds},
) where {G<:SA.AlgebraElement}
    basis, multipliers_bases =
        half_newton_polytope(p, gs, vars, maxdegree, filter.outer_approximation)
    bases = copy(multipliers_bases)
    push!(bases, basis)
    gs = copy(gs)
    push!(
        gs,
        MB.constant_algebra_element(MB.implicit_basis(SA.basis(p)), eltype(G)),
    )
    filtered_bases = post_filter(p, gs, bases)
    # The last one will be recomputed by the ideal certificate
    return filtered_bases[end], filtered_bases[1:(end-1)]
end

function half_newton_polytope(p, gs, vars, maxdegree, filter, ::Nothing)
    return half_newton_polytope(p, gs, vars, maxdegree, filter)
end

# Truncated ideal of the equalities of the domain if the Gram bases should
# take them into account and `nothing` otherwise. The polynomials of degree at
# most `maxdegree` should be in the ideal if and only if they are in this
# truncated ideal.
_truncated_ideal(_, _) = nothing

function _truncated_ideal(domain::SemialgebraicSets.TruncatedAlgebraicSet, _)
    return SemialgebraicSets.ideal(domain)
end

# If `I` is a Gröbner basis for a graded monomial ordering, a polynomial of
# degree `d` is in `I` if and only if it is equal to `∑ λ_j h_j` where `h_j`
# are the elements of the Gröbner basis and the degree of each `λ_j h_j` is at
# most `d`.
function _truncated_ideal(domain::AlgebraicSet, maxdegree)
    I = SemialgebraicSets.ideal(domain)
    if SemialgebraicSets.is_gröbner_basis(I) &&
       MP.ordering(eltype(SemialgebraicSets.equalities(domain))) isa MP.Graded
        return SemialgebraicSets.truncated(I, maxdegree)
    end
    return
end

function _truncated_ideal(domain::BasicSemialgebraicSet, maxdegree)
    return _truncated_ideal(SemialgebraicSets.algebraic_set(domain), maxdegree)
end

# Gram bases of `σ_0` and `σ_i` for a certificate
# `p = σ_0 + ∑ σ_i g_i + ∑ λ_j h_j` where the degree of `σ_0` and `σ_i g_i` is at
# most `maxdegree` and `∑ λ_j h_j` is in the truncated ideal `ideal`.
# This implements [L24, Algorithm 1]. As the signs of the coefficients of
# `λ_j h_j` are unknown, the degree bounds of [L24, Theorem 4] reduce to
# `maxdegree`. The bases are then reduced with [L24, Theorem 2] and
# [L24, Theorem 3] until they do not change.
#
# [L24] Legat, Benoît and De Moor, Bart
# *Reducing Sum-of-Squares constraints over a domain*
function half_newton_polytope(
    p::SA.AlgebraElement,
    gs::AbstractVector{G},
    vars,
    maxdegree,
    ::NewtonFilter{<:NewtonDegreeBounds},
    ideal::SemialgebraicSets.TruncatedIdeal,
) where {G<:SA.AlgebraElement}
    gs = copy(gs)
    push!(
        gs,
        MB.constant_algebra_element(MB.implicit_basis(SA.basis(p)), eltype(G)),
    )
    n = length(vars)
    bounds = DegreeBounds(
        0,
        maxdegree,
        _monomial(vars, zeros(Int, n)),
        _monomial(vars, fill(maxdegree, n)),
    )
    bases = [multiplier_basis(g, bounds) for g in gs]
    dependences = Dict{Int,Any}()
    while true
        new_bases = [
            _macaulay_filter(basis, g, ideal, vars, dependences) for
            (basis, g) in zip(bases, gs)
        ]
        new_bases = post_filter(p, gs, new_bases, ideal, vars, maxdegree)
        if all(zip(bases, new_bases)) do (a, b)
            return a.keys == b.keys
        end
            break
        end
        bases = new_bases
    end
    # The last one will be recomputed by the ideal certificate
    return bases[end], bases[1:(end-1)]
end

function _dependence(ideal, d, vars, dependences)
    return get!(dependences, d) do
        return MM.BasisDependence{MM.LinearDependence}(
            typeof(ideal)(ideal.generators, d),
            vars,
        )
    end
end

function _is_dependent(dependence, mono)
    i = SA.key_index(
        dependence.basis,
        MP.exponents(mono, MP.variables(dependence.basis)),
    )
    # A monomial that is not a column of the Macaulay matrix is independent
    return !isnothing(i) && MM.is_dependent(dependence.dependence[i])
end

# Reduce `basis` with [L24, Theorem 2]: if a monomial `α` of `basis` is
# `d`-dependent where `d = ideal.maxdegree - maxdegree(basis) - maxdegree(g)`,
# it can be replaced by the `d`-independent monomials smaller than `α`.
function _macaulay_filter(basis, g, ideal, vars, dependences)
    while !isempty(basis)
        d = ideal.maxdegree - _maxdegree(basis, vars) - _maxdegree(g, vars)
        if d < 0
            return basis
        end
        dependence = _dependence(ideal, d, vars, dependences)
        monos = MB.keys_as_monomials(basis)
        keep = [!_is_dependent(dependence, mono) for mono in monos]
        if all(keep)
            return basis
        end
        largest = maximum(monos[.!keep])
        new_monos = monos[keep]
        for (i, mono) in enumerate(MB.keys_as_monomials(dependence.basis))
            if mono < largest && !MM.is_dependent(dependence.dependence[i])
                push!(new_monos, mono)
            end
        end
        new_basis = MB.SubBasis{MB.Monomial}(MP.monomial_vector(new_monos))
        new_basis, _ = SA.promote_bases(new_basis, MB.implicit_basis(basis))
        if _maxdegree(new_basis, vars) == _maxdegree(basis, vars)
            return new_basis
        end
        basis = new_basis
    end
    return basis
end

function _maxdegree(basis::MB.SubBasis{MB.Monomial}, vars)
    return maximum(
        Base.Fix2(_sum_degree, vars),
        MB.keys_as_monomials(basis),
        init = 0,
    )
end

struct SignChange{T}
    sign::T
    Δ::Int
end
Base.copy(s::SignChange) = s
Base.iszero(::SignChange) = false
MA.scaling_convert(::Type, s::SignChange) = s
Base.:*(s::SignChange, α::Real) = SignChange(s.sign * α, s.Δ)
Base.:*(α::Real, s::SignChange) = SignChange(α * s.sign, s.Δ)
#Base.convert(::Type{SignChange{T}}, s::SignChange) where {T} = SignChange{T}(s.sign, s.Δ)
#Base.:+(a::SignChange, b::SignChange) = convert(SignCount, a) + b

struct SignCount
    unknown::Int
    positive::Int
    negative::Int
end
SignCount() = SignCount(0, 0, 0)
Base.iszero(::SignCount) = false
function _sign(c::SignCount)
    if !iszero(c.unknown)
        return missing
    elseif iszero(c.positive)
        return -1
    elseif iszero(c.negative)
        return -1
    else
        return missing
    end
end
function Base.show(io::IO, c::SignCount)
    return print(io, "[$(c.unknown)|$(c.positive)|$(c.negative)]")
end

function Base.:*(α, a::SignCount)
    if α > 0
        return a
    elseif α < 0
        return SignCount(a.unknown, a.negative, a.positive)
    else
        error("Cannot multiply `SignCount`` with `$α`")
    end
end

Base.:*(a::SignCount, α) = α * a

function Base.:+(a::SignCount, b::SignCount)
    return SignCount(
        a.unknown + b.unknown,
        a.positive + b.positive,
        a.negative + b.negative,
    )
end

function Base.:+(c::SignCount, a::SignChange{Missing})
    #@assert c.unknown >= -a.Δ
    return SignCount(c.unknown + a.Δ, c.positive, c.negative)
end

function Base.:+(c::SignCount, a::SignChange{<:Number})
    if a.sign > 0
        #@assert c.positive >= -a.Δ
        return SignCount(c.unknown, c.positive + a.Δ, c.negative)
    elseif a.sign < 0
        #@assert c.negative >= -a.Δ
        return SignCount(c.unknown, c.positive, c.negative + a.Δ)
    elseif iszero(a.sign)
        error(
            "A polynomial should never contain a term with zero coefficient but found `$(a.sign)`.",
        )
    else
        error("Cannot determine sign of `$(a.sign)`.")
    end
end

Base.convert(::Type{SignCount}, Δ::SignChange) = SignCount() + Δ

struct SignGram{T,B}
    sign::T
    basis::B
end
SA.basis(g::SignGram) = g.basis
function Base.getindex(g::SignGram, i, j)
    if i == j
        return SignChange(g.sign, 1)
    else
        return SignChange(missing, 1)
    end
end

struct _DictCoefficients{K,V} <: SA.AbstractCoefficients{K,V}
    inner::Dict{K,V}
end

SA.nonzero_pairs(d::_DictCoefficients) = d.inner
Base.keys(d::_DictCoefficients) = keys(d.inner)
Base.haskey(d::_DictCoefficients, k) = haskey(d.inner, k)

Base.getindex(d::_DictCoefficients{K}, key::K) where {K} = d.inner[key]

function SA.unsafe_push!(c::_DictCoefficients{K}, key::K, value) where {K}
    c.inner[key] = if haskey(c.inner, key)
        MA.operate!!(+, c.inner[key], value)
    else
        value
    end
    return c
end

function SA.unsafe_push_borrowed!(
    c::_DictCoefficients{K},
    key::K,
    value,
) where {K}
    owned_key = getkey(c.inner, key, nothing)
    if owned_key === nothing
        c.inner[MA.copy_if_mutable(key)] = value
    else
        c.inner[owned_key] = MA.operate!!(+, c.inner[owned_key], value)
    end
    return c
end

function _term(α, p::MB.BasisElement)
    return SA.algebra_element(MP.term(α, p))
end

function _term_constant_monomial(α, p::MB.BasisElement{B,M}) where {B,M}
    return _term(α, MB.BasisElement{B}(MP.constant_monomial(MP.monomial(p))))
end

# The monomials of `λ_j h_j` where the degree of `λ_j h_j` is at most
# `ideal.maxdegree` have unknown sign so they cannot be forced to zero.
_add_ideal_support!(_, ::Nothing, _, _) = nothing

function _add_ideal_support!(
    counter,
    ideal::SemialgebraicSets.TruncatedIdeal,
    vars,
    maxdegree,
)
    full = SA.basis(counter)
    for h in ideal.generators
        shift_degree = ideal.maxdegree - MP.maxdegree(h)
        if shift_degree < 0
            continue
        end
        for shift in MP.monomials(vars, 0:shift_degree)
            for mono in MP.monomials(h)
                w = shift * mono
                if MP.degree(w) <= maxdegree
                    MA.operate!(
                        SA.UnsafeAdd(),
                        counter,
                        _term(SignChange(missing, 1), full[full[w]]),
                    )
                end
            end
        end
    end
    return
end

function _weighted_gram_product(
    ::SA.OrderedTermProduct,
    cache,
    _,
    buffers,
    change,
    a,
    b,
    generator,
)
    full = SA.basis(cache)
    ms = SA.mstructure(cache)
    key, weight =
        MA.operate_to!!(buffers[1], SA.basis_product, ms, full[a], full[b])
    count = convert(SignCount, weight * change)
    # Multiplication by a fixed key maps distinct generator keys to distinct
    # product keys, so these contributions can be used without canonicalizing.
    return Iterators.map(
        SA.nonzero_pairs(SA.coeffs(generator)),
    ) do (g, coefficient)
        product, scale =
            MA.operate_to!!(buffers[2], SA.basis_product, ms, key, g)
        return product => scale * (coefficient * count)
    end
end

function _weighted_gram_product(
    ::SA.GeneralTermProduct,
    cache,
    cache2,
    _,
    change,
    a,
    b,
    generator,
)
    MA.operate_to!(cache, *, _term(change, a), MB.algebra_element(b))
    MA.operate_to!(cache2, *, cache, generator)
    return SA.nonzero_pairs(SA.coeffs(cache2))
end

function _gram_buffers(::SA.GeneralTermProduct, _)
    return nothing, nothing
end

function _gram_buffers(::SA.OrderedTermProduct, counter)
    counts = SA.coeffs(counter)
    K = SA.key_type(counts)
    op = SA.UnsafeAddMul(SA.mstructure(counter))
    return ntuple(
        _ -> MA.buffer_for(op, typeof(counts), K, K, SignCount),
        Val(2),
    )
end

# If `mono` is such that there is no other way to have `mono^2` by multiplying
# two different monomials of `monos` and `mono` is not in `X` then, the corresponding
# diagonal entry of the Gram matrix will be zero hence the whole column and row
# will be zero hence we can remove this monomial.
# See [Proposition 3.7, CLR95], [Theorem 2, L09] or [Section 2.4, BKP16].

# This is generalized here to the case with constraints as detailed in [L23].

# [CLR95] Choi, M. D. and Lam, T. Y. and Reznick, B.
# *Sum of Squares of Real Polynomials*.
# Proceedings of Symposia in Pure mathematics (1995)
#
# [L09] Löfberg, Johan.
# *Pre-and post-processing sum-of-squares programs in practice*.
# IEEE transactions on automatic control 54.5 (2009): 1007-1011.
#
# [BKP16] Sabine Burgdorf, Igor Klep, and Janez Povh.
# *Optimization of polynomials in non-commuting variables*.
# Berlin: Springer, 2016.
#
# [L23] Legat, Benoît
# *Exploiting the Structure of a Polynomial Optimization Problem*
# SIAM Conference on Applications of Dynamical Systems, 2023
function post_filter(
    poly::SA.AlgebraElement,
    generators,
    multipliers_gram_monos,
    ideal = nothing,
    vars = nothing,
    maxdegree = nothing,
)
    full = MB.implicit_basis(SA.basis(poly))
    alg = MB.algebra(full)
    style =
        if all(g -> SA.basis(g) == full, generators) &&
           all(b -> MB.implicit_basis(b) == full, multipliers_gram_monos)
            SA.term_product_style(SA.mstructure(alg), SA.comparable(full))
        else
            SA.GeneralTermProduct()
        end
    return _post_filter(
        style,
        poly,
        generators,
        multipliers_gram_monos,
        ideal,
        vars,
        maxdegree,
        alg,
    )
end

function _post_filter(
    style,
    poly,
    generators,
    multipliers_gram_monos,
    ideal,
    vars,
    maxdegree,
    alg,
)
    # The counter needs unique keys and does not need to keep them sorted.
    K = SA.key_type(SA.basis(alg))
    counts = _DictCoefficients(Dict{K,SignCount}())
    counter = SA.AlgebraElement(counts, alg)
    buffers = _gram_buffers(style, counter)
    cache = zero(SignCount, alg)
    cache2 = zero(SignCount, alg)
    for (mono, v) in SA.nonzero_pairs(SA.coeffs(poly))
        MA.operate!(
            SA.UnsafeAdd(),
            counter,
            _term(SignChange(_sign(v), 1), SA.basis(poly)[mono]),
        )
    end
    _add_ideal_support!(counter, ideal, vars, maxdegree)
    gram_counts = _DictCoefficients(empty(counts.inner))
    gram = SA.AlgebraElement(gram_counts, alg)
    for (mult, gram_monos) in zip(generators, multipliers_gram_monos)
        if MP.variables(mult) != MP.variables(poly)
            error(
                "Generator has variables $(MP.variables(mult)) and poly $(MP.variables(poly))",
            )
        end
        if MP.variables(gram_monos) != MP.variables(poly)
            error(
                "Multipliers has variables $(MP.variables(gram_monos)) and poly $(MP.variables(poly))",
            )
        end
        empty!(gram_counts.inner)
        MA.buffered_operate!(
            buffers[1],
            SA.UnsafeAdd(),
            gram,
            SA.QuadraticForm{SA.star}(SignGram(-1, gram_monos)),
        )
        MA.buffered_operate!(
            buffers[1],
            SA.UnsafeAddMul(*),
            counter,
            mult,
            gram,
        )
    end
    back = Dict{SA.key_type(counts),Vector{Tuple{Int,Int}}}()
    keep = [ones(Bool, length(monos)) for monos in multipliers_gram_monos]
    # Finish consuming each product before reusing the multiplication caches.
    pending = Tuple{Int,Int}[]
    symmetric =
        style isa SA.OrderedTermProduct &&
        MP.is_commutative(MP.variables(poly)) &&
        all(isreal, MP.variables(poly))
    # An off-diagonal entry has unknown sign in both orientations.
    off_diagonal = SignChange(missing, symmetric ? -2 : -1)
    # `a_star` is the adjoint of the element of the row of the Gram matrix
    function decrease(change, a_star, b, generator)
        product = _weighted_gram_product(
            style,
            cache,
            cache2,
            buffers,
            change,
            a_star,
            b,
            generator,
        )
        for (key, value) in product
            SA.unsafe_push_borrowed!(counts, key, value)
            if !ismissing(_sign(counts[key]))
                edges = pop!(back, key, nothing)
                if edges !== nothing
                    append!(pending, edges)
                end
            end
        end
        return
    end
    function delete_pending()
        while !isempty(pending)
            i, j = pop!(pending)
            if !keep[i][j]
                continue
            end
            keep[i][j] = false
            a = multipliers_gram_monos[i][j]
            a_star = SA.star(a)
            decrease(SignChange(-1, -1), a_star, a, generators[i])
            for (k, b) in enumerate(multipliers_gram_monos[i])
                if keep[i][k]
                    decrease(off_diagonal, a_star, b, generators[i])
                    if !symmetric
                        decrease(off_diagonal, SA.star(b), a, generators[i])
                    end
                end
            end
        end
        return
    end
    for i in eachindex(generators)
        for (j, mono) in enumerate(multipliers_gram_monos[i])
            product = _weighted_gram_product(
                style,
                cache,
                cache2,
                buffers,
                SignChange(1, 1),
                SA.star(mono),
                mono,
                generators[i],
            )
            for (key, _) in product
                # The counter already owns each key in the product.
                owned_key = getkey(counts.inner, key, key)
                if ismissing(_sign(counts[owned_key]))
                    push!(get!(Vector{Tuple{Int,Int}}, back, owned_key), (i, j))
                else
                    push!(pending, (i, j))
                    break
                end
            end
            delete_pending()
        end
    end
    return [
        SA.sub_basis(gram_monos, keep) for
        (keep, gram_monos) in zip(keep, multipliers_gram_monos)
    ]
end

function _weight_type(::Type{T}, ::Type{BT}) where {T,BT}
    return SA.AlgebraElement{
        T,
        MA.promote_operation(
            MB.algebra,
            MA.promote_operation(MB.implicit_basis, BT),
        ),
        MA.promote_operation(
            SA.coeffs,
            MP.polynomial_type(MP.monomial_type(BT), T),
        ),
    }
end

function half_newton_polytope(a::SA.AlgebraElement, vars, filter)
    return half_newton_polytope(
        a,
        _weight_type(Bool, typeof(SA.basis(a)))[],
        vars,
        _maxdegree(a, vars),
        filter,
    )[1]
end

function half_newton_polytope(a::SA.AlgebraElement, filter)
    return half_newton_polytope(a, MP.variables(a), filter)
end

function half_newton_polytope(basis::MB.SubBasis, args...)
    a = MB.algebra_element(
        SA.SparseCoefficients(
            basis.keys,
            ones(length(basis)),
            SA.comparable(MB.implicit_basis(basis)),
        ),
        MB.implicit_basis(basis),
    )
    return half_newton_polytope(a, args...)
end

function monomials_half_newton_polytope(monos, args...)
    return MB.keys_as_monomials(
        half_newton_polytope(MB.SubBasis{MB.Monomial}(monos), args...),
    )
end
