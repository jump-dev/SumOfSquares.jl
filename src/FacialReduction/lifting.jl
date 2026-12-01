struct Step
    before::Vector{SP.SparseMatrixCSC{Q,Int}}
    witness::Vector{Q} # in original packed covector coordinates
end

# Convert an ordinary packed covector into the symmetric trace multiplier.
function _matrix(v, n)
    M = zeros(eltype(v), n, n)
    for j in 1:n, i in 1:j
        M[i, j] = M[j, i] = v[_triangle(i, j)] / (i == j ? 1 : 2)
    end
    return M
end

function _compress(b, U, v)
    if eltype(v) == Float64
        U = Float64.(U)
    end
    if b.set isa PSD
        return U' * _matrix(v[b.rows], size(U, 1)) * U
    end
    return U' * v[b.rows]
end

# Section 5 of Permenter--Parrilo. In range(W) ⊕ ker(W), only the
# leading block of S + αW can change. Its Schur complement determines α.
function _shift(S::AbstractMatrix, W, tol)
    if isempty(S)
        return 0.0
    end
    w, P = LA.eigen(LA.Symmetric(W))
    pos = w .> tol * maximum(abs, w)
    N = P[:, .!pos]
    R = P[:, pos]
    d, V = LA.eigen(LA.Symmetric(N' * S * N))
    δ = tol * max(1, LA.opnorm(S, Inf))
    if minimum(d; init = 0.0) < -δ
        return nothing
    end
    B = R' * S * N * V
    if maximum(abs, B[:, d .<= δ]; init = 0.0) > δ
        return nothing
    elseif isempty(w[pos])
        return 0.0
    end
    C = B[:, d .> δ]
    H = R' * S * R - C * LA.Diagonal(1 ./ d[d .> δ]) * C'
    D = LA.Diagonal(1 ./ sqrt.(w[pos]))
    return max(0.0, -LA.eigmin(LA.Symmetric(D*H*D)))
end

function _shift(s::AbstractVector, w, tol)
    a = 0.0
    for i in eachindex(w)
        if w[i] > 0
            a = max(a, -s[i]/w[i])
        elseif s[i] < -tol
            return nothing
        end
    end
    return a
end

function _step_shift(y, step, blocks, tol)
    w = Float64.(step.witness)
    α = 0.0
    for (b, U) in zip(blocks, step.before)
        if b.set isa MOI.Zeros
            continue
        end
        a = _shift(_compress(b, U, y), _compress(b, U, w), tol)
        if isnothing(a) || !isfinite(a)
            return nothing
        end
        α = max(α, a)
    end
    return α
end

function _lift(y, steps, blocks, F)
    if isempty(steps)
        return y
    end
    tol = 1e-8
    z = copy(y)
    for step in Iterators.reverse(steps)
        α = _step_shift(z, step, blocks, tol)
        if isnothing(α)
            return nothing
        end
        z .+= α .* Float64.(step.witness)
    end
    if !all(isfinite, z)
        return nothing
    end
    # A large shift can lose the original stationarity or objective in
    # floating point, even though F' times every exact witness is zero.
    target = F' * y
    if any(abs.(F' * z - target) .> tol .* (1 .+ abs.(target)))
        return nothing
    end
    for b in blocks
        if b.set isa PSD && !isempty(b.rows)
            M = _matrix(z[b.rows], size(b.basis, 1))
            if LA.eigmin(LA.Symmetric(M)) < -tol * max(1, LA.opnorm(M, Inf))
                return nothing
            end
        elseif b.set isa MOI.Nonnegatives && any(<(-tol), z[b.rows])
            return nothing
        end
    end
    return z
end

# Symmetric elimination over the rationals. At a zero pivot the rest of
# the column must vanish for the matrix to be PSD. The unscaled upper
# triangular rows at positive pivots give equations for its kernel.
function _psd_echelon(A)
    S = copy(A)
    pivots = Int[]
    for i in axes(S, 1)
        d = S[i, i]
        v = @view S[(i+1):end, i]
        if d < 0 || (iszero(d) && !all(iszero, v))
            return nothing
        elseif d > 0
            push!(pivots, i)
            S[(i+1):end, (i+1):end] .-= v * v' / d
        end
    end
    return S, pivots
end

function _kernel(echelon)
    S, pivots = echelon
    free = setdiff(axes(S, 1), pivots)
    basis = _identity(size(S, 1))[:, free]
    if isempty(pivots) || isempty(free)
        return free, basis
    end
    N = Matrix(basis)
    for i in Iterators.reverse(pivots), j in eachindex(free)
        N[i, j] =
            -LA.dot(
                view(S, i, (i+1):size(S, 1)),
                view(N, (i+1):size(N, 1), j),
            ) / S[i, i]
    end
    return free, SP.sparse(N)
end

# Test the deepest face first. A later block coupling can prevent the last
# step from lifting even when several earlier steps have a common witness.
function _certificate(steps, blocks)
    face = _embedding.(blocks)
    for k in length(steps):-1:2
        y = _combined_witness(view(steps, 1:k), blocks, face)
        if !isnothing(y)
            return y
        end
        face = steps[k].before
    end
    return first(steps).witness
end

function _combined_witness(steps, blocks, face)
    # Choose exact integer multiples using the floating-point Schur test,
    # then check cone membership and the exposed face over the rationals.
    y = copy(last(steps).witness)
    for s in Iterators.reverse(steps[1:(end-1)])
        α = _step_shift(Float64.(y), s, blocks, 1e-10)
        if isnothing(α)
            return nothing
        end
        y .+= (ceil(BigInt, α)+1) .* s.witness
    end
    for (b, U) in zip(blocks, face)
        if b.set isa PSD
            M = _matrix(y[b.rows], size(b.basis, 1))
            echelon = _psd_echelon(M)
            if isnothing(echelon) ||
               !iszero(M*U) ||
               length(last(echelon)) != size(U, 1)-size(U, 2)
                return nothing
            end
        elseif b.set isa MOI.Nonnegatives
            a = y[b.rows]
            retained = vec(sum(U; dims = 2)) .!= 0
            if any(<(0), a) || iszero.(a) != retained
                return nothing
            end
        end
    end
    return y ./ maximum(abs, y)
end
