function _check_hermite_params(w_perp, w_para, vr_perp)
    w_perp > 0 && w_para > 0 || throw(ArgumentError("HermiteVDF needs w_perp, w_para > 0: a cold population has no expansion"))
    vr_perp ≥ 0 || throw(ArgumentError("HermiteVDF needs vr_perp ≥ 0"))
    return nothing
end

_hermite_params(w_perp, w_para, vd_para, vr_perp) =
    promote(map(si_velocity, (w_perp, w_para, vd_para, vr_perp))...)

"""
    HermiteVDF(; w_perp, w_para, coefficients, vd_para = 0, vr_perp = 0)

Hermite series about a Gaussian ring. `coefficients` are stored as given (not normalized).
"""
struct HermiteVDF{T, A <: AbstractMatrix}
    w_perp::T
    w_para::T
    vd_para::T
    vr_perp::T
    coefficients::A
    function HermiteVDF(w_perp::T, w_para::T, vd_para::T, vr_perp::T, coefficients::A) where {T, A <: AbstractMatrix}
        _check_hermite_params(w_perp, w_para, vr_perp)
        isempty(coefficients) && throw(ArgumentError("HermiteVDF needs at least one coefficient"))
        return new{T, A}(w_perp, w_para, vd_para, vr_perp, coefficients)
    end
end

HermiteVDF(; w_perp, w_para, alm = nothing, coefficients = nothing, vd_para = zero(w_para), vr_perp = zero(w_perp)) =
    HermiteVDF(_hermite_params(w_perp, w_para, vd_para, vr_perp)..., _coefficients(coefficients, alm))

Base.broadcastable(d::HermiteVDF) = Ref(d)
isgyrotropic(::Type{<:HermiteVDF}) = true

_reference_peak(r) = pdf(GaussianRing(; r.vr_perp, r.w_perp, vth_para = r.w_para, r.vd_para), r.vr_perp, r.vd_para)

struct _HermitePDF{D <: HermiteVDF, F} <: Function
    d::D
    f₀::F
end
(f::_HermitePDF)(v) = f(hypot(v[1], v[2]), v[3])
function (f::_HermitePDF)(v_perp, v_para)
    d = f.d
    v_perp, v_para = abs(si_velocity(v_perp)), si_velocity(v_para)
    c = d.coefficients
    Base.require_one_based_indexing(c)
    hpara = weighted_hermites(v_para, d.vd_para, d.w_para, size(c, 1) - 1)
    hperp = weighted_hermites(v_perp, d.vr_perp, d.w_perp, size(c, 2) - 1)
    series = @no_escape begin
        buf = _temp_array(eltype(hpara), length(hpara))
        copyto!(buf, hpara)
        s = zero(promote_type(eltype(c), eltype(hpara), eltype(hperp)))
        @inbounds for (m, hm) in enumerate(hperp)
            t = zero(s)
            @simd for l in eachindex(buf)
                t = muladd(c[l, m], buf[l], t)
            end
            s = muladd(hm, t, s)
        end
        s
    end
    return f.f₀ * series
end

pdf(d::HermiteVDF) = _HermitePDF(d, _reference_peak(d))
pdf(d::HermiteVDF, v_perp, v_para) = pdf(d)(v_perp, v_para)
pdf(d::HermiteVDF, v) = pdf(d)(v)

# Nodes `v_perp`, `v_para` and values `f[i_perp, i_para]` to integrate `vdf` against the basis about `ref`.
# Out to 10 widths the basis has decayed for orders up to ~40; the trapezoid rule converges spectrally in the step.
function _samples(vdf, ref)
    (; w_perp, w_para, vd_para, vr_perp) = ref
    v_perp = range(zero(w_perp), vr_perp + 10 * w_perp; step = w_perp / 20)
    v_para = range(vd_para - 10 * w_para, vd_para + 10 * w_para; step = w_para / 20)
    f = pdf(vdf)
    return v_perp, v_para, [f(x, z) for x in v_perp, z in v_para]
end
# Not through `pdf`, whose bilinear interpolant is O(h²) off.
_samples(d::GyrotropicGridVDF, _) = (collect(d.v_perp), collect(d.v_para), Array(d.f) ./ d.n)

"""
    hermite_reference(vdf) -> (; w_perp, w_para, vd_para, vr_perp)

Shifted-Gaussian reference [m/s] that `vdf` is expanded about: its thermal speeds and mean drift,
so a model and its tabulation expand alike, unless the model has a width that makes its series finite.
"""
hermite_reference(d::GaussianRing) = (; d.w_perp, w_para = d.vth_para, d.vd_para, d.vr_perp)
# About θ⊥ the loss cone is a finite series for integer j, and converges slowly about vth_perp.
hermite_reference(d::DoryGuestHarris) =
    (; w_perp = d.vth_perp / sqrt(1 + d.loss_cone), w_para = d.vth_para, d.vd_para, vr_perp = zero(d.vd_para))
function hermite_reference(d::AbstractVDF)
    w_perp, w_para = vth_perp_para(d)
    vd_para = mean(d)[3]
    return (; w_perp, w_para, vd_para, vr_perp = zero(vd_para))
end

"""
    HermiteVDF(vdf::AbstractVDF; w_perp, w_para, vd_para, vr_perp, N_para = 16, N_perp = 16)

Expand a gyrotropic model about [`hermite_reference`](@ref) and normalize to unit density.
"""
function HermiteVDF(
        vdf::AbstractVDF; w_perp = nothing, w_para = nothing, vd_para = nothing, vr_perp = nothing,
        N_para = 16, N_perp = 16, atol = nothing,
    )
    isgyrotropic(vdf) || throw(ArgumentError("HermiteVDF expands gyrotropic models, not $(nameof(typeof(vdf)))"))
    r = hermite_reference(vdf)
    w_perp, w_para, vd_para, vr_perp = _hermite_params(
        @something(w_perp, r.w_perp), @something(w_para, r.w_para),
        @something(vd_para, r.vd_para), @something(vr_perp, r.vr_perp),
    )
    _check_hermite_params(w_perp, w_para, vr_perp)
    N_para ≥ 0 && N_perp ≥ 0 || throw(ArgumentError("Hermite orders must be nonnegative"))
    ref = (; w_perp, w_para, vd_para, vr_perp)
    # Exact single term about its own reference. Projecting a ring (`vr_perp > 0`) does not recover c₀₀ = 1
    # because `hermite_coefficients` extends f evenly to v⊥ < 0, adding a mirror peak at -vr_perp.
    if vdf isa Union{BiMaxwellian, GaussianRing} && (w_perp, w_para, vd_para, vr_perp) == _hermite_params(r.w_perp, r.w_para, r.vd_para, r.vr_perp)
        return HermiteVDF(w_perp, w_para, vd_para, vr_perp, ones(typeof(w_perp), 1, 1))
    end
    c = hermite_coefficients(_samples(vdf, ref)..., ref; N_para, N_perp)
    isnothing(atol) || (c = _threshold(c, atol))
    density = _series_density(c, float(vr_perp / w_perp))
    isfinite(density) && density > 0 || throw(ArgumentError("the expansion has density $density, not positive: raise the orders or change the reference"))
    return HermiteVDF(w_perp, w_para, vd_para, vr_perp, c ./ density)
end
HermiteVDF(d::HermiteVDF) = d
