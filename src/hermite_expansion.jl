# Gaussian-weighted normalized Hermite polynomials ψₙ(ζ) = exp(-ζ²) hₙ(√2 ζ),
# with hₙ = Hₙ/√(2ⁿ n!): ψ₀ = exp(-ζ²), ψₙ₊₁ = (2ζ ψₙ - √n ψₙ₋₁)/√(n + 1).
struct WeightedHermites{T}
    ζ::T
    N::Int
end
Base.length(h::WeightedHermites) = max(h.N + 1, 0)
Base.eltype(::Type{WeightedHermites{T}}) where {T} = T
function Base.iterate(h::WeightedHermites{T}) where {T}
    h.N < 0 && return nothing
    g = exp(-h.ζ^2)
    return g, (0, zero(T), g, zero(T))
end
function Base.iterate(h::WeightedHermites{T}, (n, h₋, hₙ, sₙ)) where {T}
    n == h.N && return nothing
    (iszero(hₙ) && iszero(h₋)) && return (zero(T), (n + 1, zero(T), zero(T), zero(T)))
    s₊ = sqrt(T(n + 1))
    h₊ = (2 * h.ζ * hₙ - sₙ * h₋) / s₊
    return h₊, (n + 1, hₙ, h₊, s₊)
end

weighted_hermites(v, v₀, w, N) = WeightedHermites(float((v - v₀) / w), N)

function _trapezoid_weights(x; mirrored = false)
    w = zeros(float(eltype(x)), length(x))
    for i in 1:(length(x) - 1)
        h = (x[i + 1] - x[i]) / 2
        w[i] += h
        w[i + 1] += h
    end
    # Mirrored nodes [-xₙ, …, -x₁, x₁, …, xₙ] bridge [-x₁, x₁] (width 2x₁; zero at x₁ = 0).
    mirrored && !isempty(x) && x[1] > 0 && (w[1] += x[1])
    return w
end

# B[i, n+1] = wᵢ Σₛ exp(-ζ²) hₙ(√2 ζ) at ζ = (s vᵢ - v₀)/w over s ∈ (1, -1) if `mirrored` else (1,)
function _basis(v, v₀, w, N; mirrored = false)
    T = float(promote_type(eltype(v), typeof(v₀), typeof(w)))
    B = zeros(T, length(v), N + 1)
    weights = _trapezoid_weights(v; mirrored)
    @inbounds for i in eachindex(v, weights)
        vᵢ, wᵢ = v[i], weights[i]
        for (n, h) in enumerate(weighted_hermites(vᵢ, v₀, w, N))
            B[i, n] += wᵢ * h
        end
        if mirrored
            for (n, h) in enumerate(weighted_hermites(-vᵢ, v₀, w, N))
                B[i, n] += wᵢ * h
            end
        end
    end
    return B
end

"""
    hermite_coefficients(v_perp, v_para, f, ref; N_para, N_perp)

Raw projection coefficients about `ref = (; w_perp, w_para, vd_para, vr_perp)` of the samples
`f[i, j] = f(v_perp[i], v_para[j])`, by trapezoid quadrature on the nodes.

The functions `hₙ(ξ) exp(-ξ²/2)` are orthogonal over the whole line, so with `f` continued evenly to `v⊥ < 0`

    c[l+1, m+1] = 2/(π w∥ w⊥ f₀(vr_perp, vd_para)) ∫∫ f hₗ(ξ∥) hₘ(ξ⊥) exp(-(ξ∥² + ξ⊥²)/2) dv∥ dv⊥
"""
function hermite_coefficients(v_perp, v_para, f, ref; N_para, N_perp)
    (; w_perp, w_para, vd_para, vr_perp) = ref
    Bperp = _basis(v_perp, vr_perp, w_perp, N_perp; mirrored = true)
    Bpara = _basis(v_para, vd_para, w_para, N_para)
    f₀ = _reference_peak(ref)
    return (2 / (π * w_para * w_perp * f₀)) .* (transpose(Bpara) * transpose(f) * Bperp)
end

# A[n+1] = ∫ₐ^∞ hₙ(√2 t) exp(-t²) dt for n = 0:N. By parts, √(n+1) Aₙ₊₁ = hₙ(√2 a) exp(-a²) + √n Aₙ₋₁.
function _hermite_integrals(N, a::T) where {T}
    A = Vector{T}(undef, N + 1)
    A[1] = sqrt(T(π)) / 2 * erfc(a)
    @inbounds for (k, h) in enumerate(WeightedHermites(a, N - 1))
        n = k - 1
        prev = n ≥ 1 ? sqrt(T(n)) * A[n] : zero(T)
        A[k + 1] = (h + prev) / sqrt(T(k))
    end
    return A
end

# Gaussian expectations of hₗ(√2 ζ). Odd orders integrate to zero on the line.
function _parallel_weights(L, ::Type{T}) where {T}
    z = zeros(T, L)
    z[1] = one(T)
    @inbounds for l in 2:2:(L - 1)
        z[l + 1] = sqrt(T(l - 1) / l) * z[l - 1]
    end
    return z
end

# Expectations of hₘ under the cylindrical ring measure χ exp(-(χ-r)²) dχ, χ ≥ 0.
# With t = χ - r: χ hₘ = (t + r) hₘ = (√(m+1) hₘ₊₁ + √m hₘ₋₁)/2 + r hₘ.
function _radial_weights(N, r::T) where {T}
    A = _hermite_integrals(N, -r)
    x = Vector{T}(undef, N)
    @inbounds for m in 0:(N - 1)
        prev = m ≥ 1 ? sqrt(T(m)) * A[m] : zero(T)
        x[m + 1] = (sqrt(T(m + 1)) * A[m + 2] + prev) / 2 + r * A[m + 1]
    end
    x ./= first(x)
    return x
end

function _series_density(c, r)
    z = _parallel_weights(size(c, 1), typeof(r))
    x = _radial_weights(size(c, 2), r)
    return dot(z, c, x)
end
