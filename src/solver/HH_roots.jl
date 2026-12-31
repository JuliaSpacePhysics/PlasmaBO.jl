# BOHH's roots are the zeros of det D(ω), D the E rows of the reduced operator with its states and B eliminated:
#   D(ω) = ωI - K/ω - Σₜ Lₜ Rₜ/(ω - ξₜ),   K = k²I - kkᵀ.
# D's terms are rounded one by one, so its roots keep the digits the dense eigensolver loses at large J.

# D(ω) by its distinct poles x + iy, with their summed residues qr + i qi in the axes
# (ŷ × k̂, ŷ, k̂), where K = diag(k², k², 0): in (x, y, z), k²/ω terms would cancel in det D at large k.
# Residues keep `_coupling!`'s structure in these axes, so `_ENTRIES` determine them. Real and imaginary
# parts are apart for SIMD; `g` is scratch.
const _ENTRIES = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))

function _secular((; ξ, L, R), k)
    T = real(eltype(ξ))
    k² = T(abs2(k))
    s, c = iszero(k²) ? (zero(T), one(T)) : (T(k.k_perp), T(k.k_para)) ./ sqrt(k²)
    firsts = [t for t in eachindex(ξ) if t == 1 || ξ[t] != ξ[t - 1]]
    P = length(firsts)
    m = diff(push!(copy(firsts), length(ξ) + 1))
    qr, qi = zeros(T, P, 6), zeros(T, P, 6)
    for p in 1:P, t in range(firsts[p]; length = m[p])
        l = (c * L[1, t] - s * L[3, t], L[2, t], s * L[1, t] + c * L[3, t])
        r = (c * R[t, 1] - s * R[t, 3], R[t, 2], s * R[t, 1] + c * R[t, 3])
        for (e, (a, b)) in enumerate(_ENTRIES)
            qr[p, e] += real(l[a] * r[b])
            qi[p, e] += imag(l[a] * r[b])
        end
    end
    return (; x = real.(ξ[firsts]), y = imag.(ξ[firsts]), qr, qi, k², g = zeros(T, P, 4))
end

# Columns of the 3×3 matrix with entries `_ENTRIES`, plus a diagonal
_columns((xx, xy, xz, yy, yz, zz), (dx, dy, dz)) = ((xx + dx, -xy, xz), (xy, yy + dy, -yz), (xz, yz, zz + dz))
_cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
_dotu(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

# det D and (det D)′ at ω
function _det((; x, y, qr, qi, k², g), ω::Complex{T}) where {T}
    ωr, ωi = reim(ω)
    @inbounds @simd for t in eachindex(x, y)
        dr, di = ωr - x[t], ωi - y[t]
        d = inv(dr^2 + di^2)
        gr, gi = dr * d, -di * d                    # 1/(ω - ξ)
        g[t, 1], g[t, 2] = gr, gi
        g[t, 3], g[t, 4] = gr^2 - gi^2, 2gr * gi    # 1/(ω - ξ)²
    end
    sums = ntuple(Val(6)) do e
        ar = ai = br = bi = zero(T)
        @inbounds @simd for t in eachindex(x)
            a, b = qr[t, e], qi[t, e]
            ar += a * g[t, 1] - b * g[t, 2]
            ai += a * g[t, 2] + b * g[t, 1]
            br += a * g[t, 3] - b * g[t, 4]
            bi += a * g[t, 4] + b * g[t, 3]
        end
        (complex(ar, ai), complex(br, bi))
    end
    h, dh = ω - k² / ω, 1 + k² / ω^2
    D₁, D₂, D₃ = _columns(.-first.(sums), (h, h, ω))
    dD = _columns(last.(sums), (dh, dh, one(ω)))
    cof = (_cross(D₂, D₃), _cross(D₃, D₁), _cross(D₁, D₂))
    return (; det = _dotu(D₁, cof[1]), ddet = sum(_dotu.(cof, dD)))
end

function pointsolver(prob, alg::BOHH)
    T = realtype(prob)
    params = prepare(alg, prob.plasma.populations, T)
    return function (k)
        omega = eigvals!(_operator(params, k, alg, Complex{T}))
        return (; omega, resid = nothing, nevals = 1, converged = true)
    end
end

# Newton on det D(ω) = 0. det D cancels, so convergence is judged on the step δ: below atol, or no longer
# halving below √atol. A full step from a poor seed can land in a neighbouring root's basin, so steps are
# damped by λ = min(1, 1/2h), h the last step's relative departure from its linear prediction (1 - λ)δ;
# λ = 1/2 at the seed, where h is unknown.
function _newton_det(secular, ω, atol, maxiter)
    prev = oftype(abs(ω), Inf)
    λ = oftype(prev, 0.5)
    δ₀ = zero(ω)
    for it in 1:maxiter
        (; det, ddet) = _det(secular, ω)
        δ = det / ddet
        isfinite(δ) || return oftype(ω, NaN), it, ReturnCode.Failure
        step = abs(δ) / max(abs(ω - δ), 1)
        (step <= atol || (step <= sqrt(atol) && step > prev / 2)) && return ω - δ, it, ReturnCode.Success
        it > 1 && (λ = min(1, abs(λ * δ₀) / 2abs(δ - (1 - λ) * δ₀)))
        ω -= λ * δ
        prev, δ₀ = step, δ
    end
    return oftype(ω, NaN), maxiter, ReturnCode.MaxIters
end

# A root of BOHH's own rational relation from ω0.
function seedsolver(prob, alg::BOHH; atol = 1.0e-12, maxiter = 50)
    T = realtype(prob)
    params = prepare(alg, prob.plasma.populations, T)
    return function (k, ω0)
        secular = _secular(_reduced_states(params, k, alg, Complex{T}), k)
        ω, nevals, retcode = _newton_det(secular, Complex{T}(ω0), atol, maxiter)
        return (; omega = ω, resid = nothing, nevals, retcode)
    end
end
