# All eigenvalues of the reduced operator via Ehrlich–Aberth on
#   p(ω) = ω³ det D(ω) Πₜ (ω - ξₜ),   D(ω) = ωI - K/ω - Σₜ Lₜ Rₜ/(ω - ξₜ),   K = k²I - kkᵀ,
#   zᵢ ← zᵢ - (p′/p(zᵢ) - Σⱼ≠ᵢ 1/(zᵢ - zⱼ))⁻¹,   p′/p = (det D)′/det D + Σₜ 1/(ω - ξₜ) + 3/ω.
# O(n²) vs O(n³) for dense `eigvals`, and avoids its digit loss at large J.

# Distinct poles x + iy (multiplicity m) and summed residues qr + i qi in (ŷ × k̂, ŷ, k̂), where
# K = diag(k², k², 0) (avoids k²/ω cancellation in det D at large k). Rotating around ŷ preserves
# `_coupling!` symmetry, so `_ENTRIES` suffices. SoA layout for SIMD; `g` is `_det` scratch.
const _ENTRIES = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))

function _secular((; ξ, L, R, center), k)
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
    return (; x = real.(ξ[firsts]), y = imag.(ξ[firsts]), m, qr, qi, center = center[firsts], k², g = zeros(T, P, 4))
end

# Columns of the `_coupling!` matrix with added diagonal
_columns((xx, xy, xz, yy, yz, zz), (dx, dy, dz)) = ((xx + dx, -xy, xz), (xy, yy + dy, -yz), (xz, yz, zz + dz))
_cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
_dotu(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

# det D, (det D)′, and Σ m/(ω - ξ) at ω
function _det((; x, y, m, qr, qi, k², g), ω::Complex{T}) where {T}
    ωr, ωi = reim(ω)
    σr = σi = zero(T)
    @inbounds @simd for t in eachindex(x, y, m)
        dr, di = ωr - x[t], ωi - y[t]
        d = inv(dr^2 + di^2)
        gr, gi = dr * d, -di * d                    # 1/(ω - ξ)
        g[t, 1], g[t, 2] = gr, gi
        g[t, 3], g[t, 4] = gr^2 - gi^2, 2gr * gi    # 1/(ω - ξ)²
        σr += m[t] * gr
        σi += m[t] * gi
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
    return (; det = _dotu(D₁, cof[1]), ddet = sum(_dotu.(cof, dD)), poles = complex(σr, σi))
end

# p′/p at ω
function _logderivative(secular, ω)
    (; det, ddet, poles) = _det(secular, ω)
    return ddet / det + poles + 3 / ω
end

# Σⱼ 1/(ω - zⱼ) over j ≠ i
function _inverse_sum(zr, zi, ω::Complex{T}, i = 0) where {T}
    ωr, ωi = reim(ω)
    sr = si = zero(T)
    @inbounds @simd for j in eachindex(zr, zi)
        dr, di = ωr - zr[j], ωi - zi[j]
        d = ifelse(j == i, zero(T), inv(dr^2 + di^2))
        sr += dr * d
        si -= di * d
    end
    return complex(sr, si)
end

_mindistance(x, y, p) = sqrt(minimum(u -> u == p ? typemax(x[p]) : (x[u] - x[p])^2 + (y[u] - y[p])^2, eachindex(x, y)))

# m[u] starts around each pole u (radius ≤ ⅓ nearest-pole gap). As k∥ → 0, a harmonic's J poles collapse
# and act externally as one pole of summed residue Q; nearly coincident harmonics (e.g. drifting species)
# merge too. Up to rank(Q) starts then move outside the cluster at √|pivot| (≤ ⅓ inter-cluster gap) so
# Newton isn't trapped inside.
function _starts((; x, y, m, qr, qi, center, k²))
    T = eltype(x)
    z = Complex{T}[]
    l, r, Q = (zeros(Complex{T}, 3, 3) for _ in 1:3)
    circle(c, ρ) = c + ρ * cispi(T(2length(z)) / 3 + T(0.3))
    left = collect(eachindex(center))
    while !isempty(left)
        c = center[first(left)]
        near(u) = abs(u - c) ≤ sqrt(eps(T)) * max(abs(c), 1)
        members = filter(p -> near(center[p]), left)
        filter!(p -> !near(center[p]), left)
        radius = maximum(u -> hypot(x[u] - c, y[u]), members)
        gap = minimum(u -> near(u) ? T(Inf) : abs(u - c), center)
        q = ntuple(e -> complex(sum(@view qr[members, e]), sum(@view qi[members, e])), 6)
        _coupling!(Q, q)
        outside = 0
        for j in 1:min(length(members) - 1, _rank_factor!(l, r, 0, Q, zero(T)))
            ρ = min(maximum(abs, view(l, :, j)), gap / 3)    # √|pivot|
            ρ > radius || continue
            outside += 1
            push!(z, circle(c, ρ))
        end
        for u in members
            ρ = min(sqrt(maximum(e -> hypot(qr[u, e], qi[u, e]), 1:6)), _mindistance(x, y, u) / 3)
            for _ in 1:m[u]
                outside > 0 ? (outside -= 1) : push!(z, circle(complex(x[u], y[u]), ρ))
            end
        end
    end
    # 6 field states: 5 nonzero above the light/plasma scale, plus the exact ∇⋅B = 0 root last (held fixed)
    ρ = sqrt(k² + sum(abs, view(qr, :, 1)) + sum(abs, view(qr, :, 6)))
    append!(z, (ρ * (1 + T(j) / 10) * cispi(T(2j) / 5 + T(0.1)) for j in 1:5))
    return push!(z, 0)
end

# Check Σ 1/(s - z) ≈ p′/p(s) once per frequency decade from 0.01 Ω_ref (below which k²/ω roundoff
# dominates) to max|z|; a single s would hide missed or doubled roots at other scales.
function _is_complete(secular, z, zr::Vector{T}, zi) where {T}
    tol = cbrt(eps(T))      # 6e-6 in Float64: above the rounding of J = 24 residues, below a missed root
    return all(-2:log10(maximum(abs, z))) do decade
        s = exp10(T(decade)) * cispi(T(0.31))
        abs(_logderivative(secular, s) - _inverse_sum(zr, zi, s)) ≤ tol * sum(w -> inv(abs(s - w)), z)
    end
end

function _all_roots(secular; maxsweeps = 60)
    T = eltype(secular.x)
    z = _starts(secular)
    zr, zi = real(z), imag(z)
    last_step = fill(T(Inf), length(z))
    active = collect(1:(length(z) - 1))
    nevals = 0
    for _ in 1:maxsweeps
        nevals += length(active)
        filter!(active) do i
            ω = complex(zr[i], zi[i])
            δ = inv(_logderivative(secular, ω) - _inverse_sum(zr, zi, ω, i))
            isfinite(δ) || return false     # exact pole or root collision
            ω -= δ
            zr[i], zi[i] = reim(ω)
            step = abs(δ) / max(abs(ω), 1)
            # Stop at roundoff, or once step stops halving below ε^(2/3) (√ε stops clustered roots early,
            # leaving spurious growth rates).
            done = step ≤ 4eps(T) || (step ≤ eps(T)^T(2 / 3) && step > last_step[i] / 2)
            last_step[i] = step
            return !done
        end
        isempty(active) && break
    end
    z .= complex.(zr, zi)
    return (; roots = z, nevals, converged = _is_complete(secular, z, zr, zi))
end

function pointsolver(prob, alg::BOHH)
    T = realtype(prob)
    params = prepare(alg, prob.plasma.populations, T)
    return function (k)
        (; roots, nevals, converged) = _all_roots(_secular(_reduced_states(params, k, alg, Complex{T}), k))
        return (; omega = sort!(roots; by = reim), resid = nothing, nevals, converged)
    end
end

# Damped Newton on det D(ω) = 0. Convergence uses step size (det D cancels near roots): ≤ atol, or
# stopped halving below √atol. Deuflhard damping λ = min(1, 1/(2h)) keeps poor seeds in-basin, with
# h = |δ - (1 - λ)δ₀| / |λδ₀| (departure from the linear step prediction; λ = 1/2 on iter 1).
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
