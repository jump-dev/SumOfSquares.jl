export DSOSPoly, SDSOSPoly, SOSPoly

# The coefficient type is converted to the value type of the model in
# `JuMP.model_convert`, so `Float64` here is just a placeholder.
function _bridge_coefficient_type(::Type{<:WeightedSOSCone{M}}) where {M}
    return _complex(Float64, M)
end

function _bridge_coefficient_type(::Type{SOSPolynomialSet{D,B,C}}) where {D,B,C}
    return _complex(Float64, matrix_cone_type(C))
end

# Listed bridges must each support their source set (see the asserts in
# `PolyJuMP.bridgeable`). `KernelBridge` only supports non-`LagrangeBasis`
# `WeightedSOSCone` variants and `LowRankBridge` only supports the
# `LagrangeBasis` variant, so dispatch on the basis type rather than listing
# both unconditionally.
function PolyJuMP.bridges(
    S::Type{<:WeightedSOSCone{M,<:MB.LagrangeBasis}},
) where {M}
    T = _bridge_coefficient_type(S)
    return Tuple{Type,Type}[(Bridges.Variable.LowRankBridge, T)]
end
function PolyJuMP.bridges(S::Type{<:WeightedSOSCone})
    T = _bridge_coefficient_type(S)
    return Tuple{Type,Type}[(Bridges.Variable.KernelBridge, T)]
end

function PolyJuMP.bridges(::Type{<:PositiveSemidefinite2x2ConeTriangle})
    return [(Bridges.Variable.PositiveSemidefinite2x2Bridge, Float64)]
end
function PolyJuMP.bridges(::Type{<:ScaledDiagonallyDominantConeTriangle})
    return [(Bridges.Variable.ScaledDiagonallyDominantBridge, Float64)]
end
function PolyJuMP.bridges(::Type{<:CopositiveInnerCone})
    return [(Bridges.Variable.CopositiveInnerBridge, Float64)]
end

# Chain the `LRO.SetDotProducts` variants produced by `Variable.LowRankBridge`
# down to whichever form the inner solver consumes natively. For low-rank-aware
# solvers (e.g. Hypatia via its `LowRankOpt` extension), the rank-1 path
# `ToPositiveBridge` lands at `Factorization{T,Vector{T},LRO.One{T}}` which
# they accept directly. For classical PSD solvers without a native low-rank
# interface (and with `KernelBridge` not applicable, e.g. because the basis is
# a `LagrangeBasis`), the fallback path `AppendSetBridge` → `DotProductsBridge`
# lands at the underlying matrix cone `S`. Both are registered;
# `LazyBridgeOptimizer`'s cost graph picks the cheapest path.
function PolyJuMP.bridges(
    ::Type{
        <:LRO.SetDotProducts{
            LRO.WITHOUT_SET,
            S,
            LRO.TriangleVectorization{
                T,
                LRO.Factorization{T,Vector{T},Array{T,0}},
            },
        },
    },
) where {S,T}
    return Tuple{Type,Type}[
        (LRO.Bridges.Variable.ToPositiveBridge, T),
        (LRO.Bridges.Variable.AppendSetBridge, T),
    ]
end
function PolyJuMP.bridges(
    ::Type{
        <:LRO.SetDotProducts{
            LRO.WITHOUT_SET,
            S,
            LRO.TriangleVectorization{
                T,
                LRO.Factorization{T,Vector{T},LRO.One{T}},
            },
        },
    },
) where {S,T}
    return Tuple{Type,Type}[(LRO.Bridges.Variable.AppendSetBridge, T)]
end
function PolyJuMP.bridges(
    ::Type{
        <:LRO.SetDotProducts{
            LRO.WITH_SET,
            S,
            LRO.TriangleVectorization{T,LRO.Factorization{T,F,D}},
        },
    },
) where {S,T,F,D}
    return Tuple{Type,Type}[(LRO.Bridges.Variable.DotProductsBridge, T)]
end

function JuMP.value(p::GramMatrix{<:JuMP.AbstractJuMPScalar})
    return GramMatrix(map(JuMP.value, p.Q), p.basis)
end

for poly in (:DSOSPoly, :SDSOSPoly, :SOSPoly)
    @eval begin
        struct $poly{B<:SA.ExplicitBasis} <: PolyJuMP.AbstractPoly
            basis::B
        end
        $poly(monos::AbstractVector{<:_APL}) =
            $poly(MB.SubBasis{MB.Monomial}(monos))
    end
end

matrix_cone_type(::SOSPoly) = MOI.PositiveSemidefiniteConeTriangle
matrix_cone_type(::DSOSPoly) = DiagonallyDominantConeTriangle
matrix_cone_type(::SDSOSPoly) = ScaledDiagonallyDominantConeTriangle

const PosPoly{PB} = Union{DSOSPoly{PB},SDSOSPoly{PB},SOSPoly{PB}}

function moi_add_variable(
    model::MOI.ModelLike,
    set::MOI.AbstractVectorSet,
    binary::Bool,
    integer::Bool,
)
    Q, _ = MOI.add_constrained_variables(model, set)
    if binary
        for q in Q
            MOI.add_constraint(model, q, MOI.ZeroOne())
        end
    end
    if integer
        for q in Q
            MOI.add_constraint(model, q, MOI.Integer())
        end
    end
    return Q
end

function _add_matrix_cone_bridges(model)
    # FIXME There is no variable bridge mechanism yet:
    #       https://github.com/jump-dev/MathOptInterface.jl/issues/710
    #       so there is no equivalent to `BridgeableConstraint`.
    #       Yet, we may need constraint bridges here if it goes through
    #       the `generic_variable_bridge`.
    #       We don't need the `ScaledDiagonallyDominantBridge` since it does
    #       not use the `generic_variable_bridge`.
    JuMP.add_bridge(model, Bridges.Variable.PositiveSemidefinite2x2Bridge)
    JuMP.add_bridge(model, Bridges.Variable.ScaledDiagonallyDominantBridge)
    JuMP.add_bridge(model, Bridges.Constraint.EmptyBridge)
    JuMP.add_bridge(model, Bridges.Constraint.PositiveSemidefinite2x2Bridge)
    JuMP.add_bridge(model, Bridges.Constraint.DiagonallyDominantBridge)
    return
end

function JuMP.add_variable(
    model::JuMP.AbstractModel,
    v::PolyJuMP.Variable{<:PosPoly},
    ::String = "",
)
    MCT = matrix_cone_type(v.p)
    set = matrix_cone(MCT, length(v.p.basis))
    _add_matrix_cone_bridges(model)
    JuMP.add_bridge(model, Bridges.Variable.CopositiveInnerBridge)
    Q = moi_add_variable(backend(model), set, v.binary, v.integer)
    return build_gram_matrix(
        JuMP.VariableRef[JuMP.VariableRef(model, vi) for vi in Q],
        v.p.basis,
        MCT,
        JuMP.value_type(typeof(model)),
    )
end
