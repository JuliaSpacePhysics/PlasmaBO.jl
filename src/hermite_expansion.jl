"""
    hermite_expansion(
        fv::AbstractMatrix{T},
        v_para::AbstractVector, v_perp::AbstractVector, w_para, w_perp;
        N_para = 16, N_perp = 16,
        vd_para = zero(T), vr_perp = zero(T)
    ) where {T}

Compute normalized Hermite polynomial coefficients (`HermiteVDF.coefficients`) from a gridded distribution function `fv[i_para, i_perp]` on uniform velocity grids.
"""
function hermite_expansion(
        fv::AbstractMatrix{T},
        v_para::AbstractVector, v_perp::AbstractVector, w_para, w_perp; N_para = 16, N_perp = 16,
        vd_para = zero(T), vr_perp = zero(T)
    ) where {T}

    nz = length(v_para)
    nx = length(v_perp)

    @assert size(fv, 1) == nz "Grid size mismatch: fv rows != length(v_para)"
    @assert size(fv, 2) == nx "Grid size mismatch: fv cols != length(v_perp)"

    # Grid spacing (assuming uniform)
    dv_para = abs(v_para[2] - v_para[1])
    dv_perp = abs(v_perp[2] - v_perp[1])

    vx_is_half_space = minimum(v_perp) >= 0
    vx0_is_first = abs(v_perp[1]) <= sqrt(eps(real(T))) * max(one(T), abs(v_perp[end]))

    Lmax = max(N_para, N_perp)

    return @no_escape begin
        inv_nrm = _temp_array(T, Lmax + 1)
        ρmat = _temp_array(T, nz, N_para + 1)
        Ueff = _temp_array(T, nx, N_perp + 1)
        tmp = _temp_array(T, N_para + 1, nx)
        _hermite_inv_norms!(inv_nrm, Lmax)

        _fill_basis_mat!(ρmat, v_para, vd_para, w_para, N_para, inv_nrm)

        if vx_is_half_space
            _fill_basis_mat_mirrored!(Ueff, v_perp, vr_perp, w_perp, N_perp, inv_nrm, vx0_is_first)
        else
            _fill_basis_mat!(Ueff, v_perp, vr_perp, w_perp, N_perp, inv_nrm)
        end

        mul!(tmp, ρmat', fv)
        a0lm = tmp * Ueff
        a0lm .*= (dv_para * dv_perp * 2 / (w_para * w_perp))

        bs = vr_perp / w_perp
        As = exp(-bs^2) + sqrt(T(π)) * bs * erfc(-bs)
        cs0 = 1 / (sqrt(T(π)^3) * w_para * w_perp^2 * As)

        a0lm ./= cs0 * sqrt(T(π))
        a0lm
    end
end

# inv_nrm[l+1] = 1 / sqrt(2^l * l! * sqrt(π)); computed incrementally to avoid
# factorial overflow and a repeated sqrt per level.
function _hermite_inv_norms!(inv_nrm, lmax)
    T = eltype(inv_nrm)
    nrm = sqrt(sqrt(T(π)))  # l = 0
    @inbounds inv_nrm[1] = inv(nrm)
    @inbounds for l in 1:lmax
        nrm *= sqrt(T(2) * l)
        inv_nrm[l + 1] = inv(nrm)
    end
    return inv_nrm
end

# Hermite recurrence H_{l+1} = 2ξ·H_l − 2l·H_{l-1}, with sentinel H_{-1}=0,
# H_0=1. Writes ψ_l(ξ)·eξ·inv_nrm[l+1] into M[i, l+1] for l in 0:lmax.
@inline function _psi_row!(M, i, ξ, eξ, lmax, inv_nrm)
    @inbounds begin
        H_prev, H_curr = zero(eltype(M)), one(eltype(M))
        for l in 0:lmax
            M[i, l + 1] = H_curr * eξ * inv_nrm[l + 1]
            H_prev, H_curr = H_curr, 2 * ξ * H_curr - 2 * l * H_prev
        end
    end
    return M
end

# Like _psi_row! but writes the sum of two recurrences in a single pass —
# used for the mirrored (half-line) vx grid.
@inline function _psi_row_pair!(M, i, ξp, eξp, ξm, eξm, lmax, inv_nrm)
    @inbounds begin
        Hp_prev, Hp_curr = zero(eltype(M)), one(eltype(M))
        Hm_prev, Hm_curr = zero(eltype(M)), one(eltype(M))
        for l in 0:lmax
            M[i, l + 1] = (Hp_curr * eξp + Hm_curr * eξm) * inv_nrm[l + 1]
            Hp_prev, Hp_curr = Hp_curr, 2 * ξp * Hp_curr - 2 * l * Hp_prev
            Hm_prev, Hm_curr = Hm_curr, 2 * ξm * Hm_curr - 2 * l * Hm_prev
        end
    end
    return M
end

function _fill_basis_mat!(M, vec, x0, μ, lmax, inv_nrm)
    sq2 = sqrt(eltype(M)(2))
    for i in eachindex(vec)
        ξ = sq2 * (vec[i] - x0) / μ
        _psi_row!(M, i, ξ, exp(-ξ^2 / 2), lmax, inv_nrm)
    end
    return M
end

# Mirror -vec[i] into the same row; if vx0_first, row 1 is taken as-is (vx=0).
function _fill_basis_mat_mirrored!(M, vec, x0, μ, lmax, inv_nrm, vx0_first)
    sq2 = sqrt(eltype(M)(2))
    for i in eachindex(vec)
        ξp = sq2 * (vec[i] - x0) / μ
        eξp = exp(-ξp^2 / 2)
        if vx0_first && i == 1
            _psi_row!(M, i, ξp, eξp, lmax, inv_nrm)
        else
            ξm = sq2 * (-vec[i] - x0) / μ
            _psi_row_pair!(M, i, ξp, eξp, ξm, exp(-ξm^2 / 2), lmax, inv_nrm)
        end
    end
    return M
end
