# h₀(ξ), …, h_N(ξ) of the normalized Hermite polynomials hₙ = Hₙ/√(2ⁿ n!): hₙ₊₁ = (√2 ξ hₙ - √n hₙ₋₁)/√(n + 1)
struct Hermites{T}
    ξ::T
    N::Int
end
Base.length(h::Hermites) = h.N + 1
Base.eltype(::Type{Hermites{T}}) where {T} = T
Base.iterate(h::Hermites{T}) where {T} = (one(T), (0, zero(T), one(T)))
function Base.iterate(h::Hermites{T}, (n, h₋, hₙ)) where {T}
    n == h.N && return nothing
    h₊ = (sqrt(T(2)) * h.ξ * hₙ - sqrt(T(n)) * h₋) / sqrt(T(n + 1))
    return h₊, (n + 1, hₙ, h₊)
end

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

# B[i, n+1] = wᵢ Σₛ hₙ(ξ) exp(-ξ²/2) at ξ = √2 (s vᵢ - v₀)/w over s ∈ (1, -1) if `mirrored` else (1,)
function _basis(v, v₀, w, N; mirrored = false)
    T = float(promote_type(eltype(v), typeof(v₀), typeof(w)))
    B = zeros(T, length(v), N + 1)
    signs = mirrored ? (1, -1) : (1,)
    for (i, (vᵢ, wᵢ)) in enumerate(zip(v, _trapezoid_weights(v; mirrored))), s in signs
        ξ = sqrt(T(2)) * (s * vᵢ - v₀) / w
        e = wᵢ * exp(-ξ^2 / 2)
        for (n, h) in enumerate(Hermites(ξ, N))
            B[i, n] += e * h
        end
    end
    return B
end

"""
    hermite_coefficients(v_perp, v_para, f, ref; N_para, N_perp)

[`HermiteVDF`](@ref) coefficients about `ref = (; w_perp, w_para, vd_para, vr_perp)` of the samples
`f[i, j] = f(v_perp[i], v_para[j])`, by trapezoid quadrature on the nodes.

The functions `hₙ(ξ) exp(-ξ²/2)` are orthogonal over the whole line, so with `f` continued evenly to `v⊥ < 0`

    c[l+1, m+1] = 2/(π w∥ w⊥ f₀(vr_perp, vd_para)) ∫∫ f hₗ(ξ∥) hₘ(ξ⊥) exp(-(ξ∥² + ξ⊥²)/2) dv∥ dv⊥
"""
function hermite_coefficients(v_perp, v_para, f, ref; N_para, N_perp)
    (; w_perp, w_para, vd_para, vr_perp) = ref
    Bperp = _basis(v_perp, vr_perp, w_perp, N_perp; mirrored = true)
    Bpara = _basis(v_para, vd_para, w_para, N_para)
    f₀ = pdf(GaussianRing(; vr_perp, w_perp, vth_para = w_para, vd_para), vr_perp, vd_para)
    return (2 / (π * w_para * w_perp * f₀)) .* (transpose(Bpara) * transpose(f) * Bperp)
end
