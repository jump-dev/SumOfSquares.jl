"""
    struct Sparsity.Ideal{S <: Sparsity.Pattern, C <: AbstractIdealCertificate} <: SumOfSquares.Certificate.AbstractIdealCertificate
        sparsity::S
        certificate::C
    end

Same certificate as `certificate` except that the Sum-of-Squares polynomial `σ`
is modelled as a sum of Sum-of-Squares polynomials with smaller bases
using the sparsity reduction `sparsity`.
"""
struct Ideal{S<:Pattern,C<:SumOfSquares.Certificate.AbstractIdealCertificate} <:
       SumOfSquares.Certificate.AbstractIdealCertificate
    sparsity::S
    certificate::C
end

function Ideal(
    sp::Union{Variable,VariableMonomial},
    gram_basis,
    zero_basis,
    cone,
    maxdegree::Nothing,
    newton_polytope,
)
    return error("`newton_of_remainder` is not supported with $(typeof(sp)).")
end
function Ideal(
    sp::Union{Variable,VariableMonomial},
    gram_basis,
    zero_basis,
    cone,
    maxdegree::Integer,
    newton_polytope,
)
    if sp isa VariableMonomial && !(gram_basis isa MB.FullBasis{MB.Monomial})
        throw(
            ArgumentError(
                "VariableMonomial requires a full monomial Gram basis.",
            ),
        )
    end
    return Ideal(
        sp,
        SumOfSquares.Certificate.MaxDegree(
            cone,
            gram_basis,
            zero_basis,
            maxdegree,
        ),
    )
end
function Ideal(
    sp::Union{Monomial,SignSymmetry},
    gram_basis,
    zero_basis,
    cone,
    maxdegree,
    newton_polytope,
)
    return Ideal(
        sp,
        SumOfSquares.Certificate.Newton(
            cone,
            gram_basis,
            zero_basis,
            newton_polytope,
            maxdegree,
        ),
    )
end

# `clique has a subset of variables`
function _maxdegree_basis(
    ambient_basis::MB.FullBasis{B},
    clique,
    maxdegree,
) where {B}
    basis = SumOfSquares.Certificate.maxdegree_gram_basis(
        MB.FullBasis{B}(clique),
        clique,
        maxdegree,
    )
    full_basis, _ = SA.promote_bases(basis, ambient_basis)
    return full_basis
end

function sparsity(
    poly,
    sp::Variable,
    certificate::SumOfSquares.Certificate.MaxDegree,
)
    return sparsity(poly, sp, certificate, SemialgebraicSets.FullSpace())
end

function sparsity(
    poly,
    ::Variable,
    certificate::SumOfSquares.Certificate.MaxDegree,
    domain,
)
    basis = MB.explicit_basis(poly)
    H, cliques = chordal_csp_graph(basis, domain, certificate.maxdegree)
    return map(cliques) do clique
        return _maxdegree_basis(
            certificate.gram_basis,
            clique,
            certificate.maxdegree,
        )
    end
end
function sparsity(
    monos,
    sp::Union{SignSymmetry,Monomial},
    gram_basis::MB.SubBasis{MB.Monomial},
)
    return MB.SubBasis{MB.Monomial}.(
        sparsity(monos, sp, MB.keys_as_monomials(gram_basis)),
    )
end
function sparsity(
    poly,
    sp::Monomial,
    certificate::SumOfSquares.Certificate.AbstractIdealCertificate,
    domain::SemialgebraicSets.TruncatedAlgebraicSet,
)
    monos = _with_equalities(
        MB.keys_as_monomials(MB.explicit_basis(poly)),
        sp,
        domain,
    )
    basis = SumOfSquares.Certificate.gram_basis(certificate, poly, domain)
    cliques, _ = _localizing_sparsity(
        monos,
        sp,
        _monos(basis),
        Tuple[],
        _equality_graphs(MP.variables(poly), domain),
    )
    return MB.SubBasis{MB.Monomial}.(cliques)
end

function sparsity(
    poly,
    sp::Union{SignSymmetry,Monomial},
    certificate::SumOfSquares.Certificate.AbstractIdealCertificate,
    domain = nothing,
)
    return sparsity(
        _with_equalities(
            MB.keys_as_monomials(MB.explicit_basis(poly)),
            sp,
            domain,
        ),
        sp,
        SumOfSquares.Certificate.gram_basis(certificate, poly, domain),
    )
end

function MB.implicit_basis(certificate::Ideal)
    return MB.implicit_basis(certificate.certificate)
end

function SumOfSquares.Certificate.gram_basis(certificate::Ideal, poly)
    return sparsity(poly, certificate.sparsity, certificate.certificate)
end
function SumOfSquares.Certificate.gram_basis(certificate::Ideal, poly, domain)
    return sparsity(poly, certificate.sparsity, certificate.certificate, domain)
end
function MA.promote_operation(
    ::typeof(SumOfSquares.Certificate.gram_basis),
    ::Type{Ideal{S,C}},
) where {S,C}
    return Vector{MA.promote_operation(SumOfSquares.Certificate.gram_basis, C)}
end
function SumOfSquares.Certificate.reduced_polynomial(
    certificate::Ideal,
    poly,
    domain,
)
    return SumOfSquares.Certificate.reduced_polynomial(
        certificate.certificate,
        poly,
        domain,
    )
end
function SumOfSquares.Certificate.zero_basis(
    certificate::Ideal,
    basis,
    domain,
    gram_bases,
    weights,
)
    return SumOfSquares.Certificate.zero_basis(
        certificate.certificate,
        basis,
        domain,
        gram_bases,
        weights,
    )
end
function MA.promote_operation(
    ::typeof(SumOfSquares.Certificate.zero_basis),
    ::Type{Ideal{S,C}},
    ::Type{B},
    ::Type{D},
    ::Type{G},
    ::Type{W},
) where {S,C,B,D,G,W}
    return MA.promote_operation(
        SumOfSquares.Certificate.zero_basis,
        C,
        B,
        D,
        G,
        W,
    )
end
function SumOfSquares.Certificate.cone(certificate::Ideal)
    return SumOfSquares.Certificate.cone(certificate.certificate)
end
function SumOfSquares.matrix_cone_type(::Type{Ideal{S,C}}) where {S,C}
    return SumOfSquares.matrix_cone_type(C)
end

function SumOfSquares.Certificate.zero_basis(certificate::Ideal)
    return SumOfSquares.Certificate.zero_basis(certificate.certificate)
end

function MA.promote_operation(
    b::typeof(SumOfSquares.Certificate.zero_basis),
    ::Type{Ideal{S,C}},
) where {S,C}
    return MA.promote_operation(b, C)
end

# Only real monomial Gram matrices with unit weights have these columns.
# Other bases, cones, and weights keep their original certificate.
_filter_gram_bases(cert, cone, basis, rhs, grams, weights) = grams

function _filter_gram_bases(
    cert::Ideal{<:Union{Variable,VariableMonomial,FixedGramBlocks}},
    ::Type{MOI.PositiveSemidefiniteConeTriangle},
    basis::MB.QuotientBasis{<:Any,<:Any,<:MB.SubBasis{MB.Monomial}},
    rhs,
    grams::Vector{<:MB.SubBasis{MB.Monomial}},
    weights,
)
    if !cert.sparsity.filter_zero_diagonals ||
       !all(isone, weights) ||
       !MP.is_commutative(MP.variables(basis))
        return grams
    end
    columns =
        Dict(m => j for (j, m) in enumerate(MB.keys_as_monomials(basis.basis)))
    projection = SparseArrays.sparse(basis.matrix)
    zero_rhs = iszero.(rhs)
    while true
        # (0, 0) means unseen. (-1, 0) means multiple contributors or an
        # off-diagonal. A positive pair identifies the sole Gram diagonal.
        owner = fill((0, 0), length(rhs))
        for (block, gram) in enumerate(grams)
            monos = MB.keys_as_monomials(gram)
            for j in eachindex(monos), i in 1:j
                col = columns[monos[i]*monos[j]]
                for k in SparseArrays.nzrange(projection, col)
                    row = SparseArrays.rowvals(projection)[k]
                    if zero_rhs[row] &&
                       !iszero(SparseArrays.nonzeros(projection)[k])
                        owner[row] = if i == j && iszero(first(owner[row]))
                            (block, i)
                        else
                            (-1, 0)
                        end
                    end
                end
            end
        end
        if !any(pair -> first(pair) > 0, owner)
            return grams
        end
        keep = [trues(length(g)) for g in grams]
        for (block, i) in owner
            if block > 0
                keep[block][i] = false
            end
        end
        grams = [SA.sub_basis(g, mask) for (g, mask) in zip(grams, keep)]
    end
end
