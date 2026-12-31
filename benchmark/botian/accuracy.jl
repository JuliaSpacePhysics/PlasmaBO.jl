using PlasmaBO, LinearAlgebra, Printf
using PlasmaPopulations: Proton, Electron, ProductBiKappa, Plasma, Population, gyrofrequency, inertial_length

# Solar-wind proton-electron plasma: ProductBiKappa (κ∥ = 8, κ⊥ = 40), B0 = 10 nT, n = 5 cm⁻³.
# Exact physical reference: BOPBK on the original ProductBiKappa (no Hermite or J-pole approximation).
const B0 = 1.0e-8
const Ωp = gyrofrequency(Proton, B0)
const dp = inertial_length(Proton, 5.0e6)
const θ0 = deg2rad(30)
const N_harm = 3

pk(vp, vz) = ProductBiKappa(; vth_perp = vp, vth_para = vz, kappa_perp = 40, kappa_para = 8)
const plasma_pbk = Plasma(
    Population(Proton, pk(3.0e4, 2.5e4); n = 5.0e6),
    Population(Electron, pk(2.0e6, 2.0e6); n = 5.0e6);
    B0,
)
const plasma_hh = Plasma(
    Population(Proton, HermiteVDF(pk(3.0e4, 2.5e4)); n = 5.0e6),
    Population(Electron, HermiteVDF(pk(2.0e6, 2.0e6)); n = 5.0e6);
    B0,
)

# Controlled variants on the same Hermite expansion:
#   unrestricted = true  -> keep all parallel orders (no J-pole moment cut)
#   dense = true         -> LAPACK `eigvals` on the reduced matrix instead of Ehrlich–Aberth
function hh_roots(plasma, k, J; N = N_harm, unrestricted = false, dense = false)
    alg = BOHH(; N, J)
    if !unrestricted && !dense
        return solve(DispersionProblem(plasma, k), alg).omega
    end
    prob, u = PlasmaBO.normalized(DispersionProblem(plasma, k))
    jpole = PlasmaBO.get_jpole_coefficients(J, Float64)
    n_mom = unrestricted ? typemax(Int) : jpole.n_moments
    species = map(sp -> PlasmaBO.HHSolverParam(sp, Float64, J, n_mom), prob.plasma.populations)
    M = PlasmaBO._dense_operator(PlasmaBO._reduced_states((; species, jpole), prob.k, alg, ComplexF64), prob.k)
    return eigvals(M) .* u.omega
end

# Match candidate roots to a reference branch; return NaN + NaN*im if no root lies within `tol`.
function match_branch(roots_list, ref, tol)
    map(roots_list, ref) do ws, r
        d, idx = findmin(w -> abs(w - r), ws)
        d ≤ tol ? ws[idx] : complex(NaN, NaN)
    end
end

# Wavevector sweep around k = 2e-5 m⁻¹ (kd_p ≈ 2.0)
const ks = [Wavevector(; k, theta = θ0) for k in range(1.5e-5, 2.5e-5; length = 21)]
const kdp = [k.k_perp / sin(θ0) * dp for k in ks]
const mid = 11   # k = 2.0e-5 m⁻¹

# Track the damped ion mode in BOPBK by continuity from the central point
const pbk_all = [solve(DispersionProblem(plasma_pbk, k), BOPBK(; N = N_harm)).omega for k in ks]
const ref_branch = Vector{ComplexF64}(undef, length(ks))
ref_branch[mid] = pbk_all[mid][argmin(abs.(pbk_all[mid] .- (0.653 - 0.190im) * Ωp))]
for i in (mid + 1):length(ks)
    ref_branch[i] = pbk_all[i][argmin(abs.(pbk_all[i] .- ref_branch[i - 1]))]
end
for i in (mid - 1):-1:1
    ref_branch[i] = pbk_all[i][argmin(abs.(pbk_all[i] .- ref_branch[i + 1]))]
end

# Check isolation: nearest other BOPBK mode at each k
const min_sep = minimum(zip(pbk_all, ref_branch)) do (ws, r)
    minimum(w -> w == r ? Inf : abs(w - r), ws)
end
@printf("BOPBK branch isolation: min neighbor separation = %.3f Ωp (using match tol = %.3f Ωp)\n",
    min_sep / Ωp, 0.5 * min_sep / Ωp)
const match_tol = 0.5 * min_sep

# Panel (a): J = 8, hold eigensolver fixed (dense) and toggle parallel truncation
const w8_unres = [hh_roots(plasma_hh, k, 8; unrestricted = true, dense = true) for k in ks]
const w8_trunc = [hh_roots(plasma_hh, k, 8; unrestricted = false, dense = true) for k in ks]
const b8_unres = match_branch(w8_unres, ref_branch, match_tol)
const b8_trunc = match_branch(w8_trunc, ref_branch, match_tol)

# Panel (b): J = 28, hold Hermite expansion fixed (all 16 orders kept) and toggle root solver
const w28_dense = [hh_roots(plasma_hh, k, 28; unrestricted = false, dense = true) for k in ks]
const w28_ea = [hh_roots(plasma_hh, k, 28; unrestricted = false, dense = false) for k in ks]
const b28_dense = match_branch(w28_dense, ref_branch, match_tol)
const b28_ea = match_branch(w28_ea, ref_branch, match_tol)

# Positive control at central k: J = 20
const w20_unres = hh_roots(plasma_hh, ks[mid], 20; unrestricted = true, dense = true)
const w20_bohh = hh_roots(plasma_hh, ks[mid], 20; unrestricted = false, dense = false)
const r_mid = ref_branch[mid]

@printf("\nCentral wavevector k = %.1e m⁻¹ (kd_p = %.2f), N = %d:\n", 2.0e-5, kdp[mid], N_harm)
@printf("  BOPBK reference : %.5f %+.5fi Ωp\n", real(r_mid / Ωp), imag(r_mid / Ωp))
for (label, wa, wb) in (
    ("J =  8 (truncation)", w8_unres[mid], w8_trunc[mid]),
    ("J = 20 (control)   ", w20_unres, w20_bohh),
    ("J = 28 (large-J)   ", w28_dense[mid], w28_ea[mid]),
)
    ma = wa[argmin(abs.(wa .- r_mid))]
    mb = wb[argmin(abs.(wb .- r_mid))]
    @printf("  %s | baseline: %.5f %+.5fi (err %.2e) | PlasmaBO: %.5f %+.5fi (err %.2e)\n",
        label,
        real(ma / Ωp), imag(ma / Ωp), abs(ma - r_mid) / abs(r_mid),
        real(mb / Ωp), imag(mb / Ωp), abs(mb - r_mid) / abs(r_mid))
end
@printf("  Matched points in panel (a) unrestricted: %d / %d\n", count(isfinite, b8_unres), length(ks))
@printf("  Matched points in panel (b) dense       : %d / %d\n", count(isfinite, b28_dense), length(ks))

using CairoMakie
fig = Figure(size = (1050, 420))

γ_ref = imag.(ref_branch) ./ Ωp
y_lo = min(minimum(γ_ref), minimum(filter(isfinite, imag.(b8_trunc) ./ Ωp)), minimum(filter(isfinite, imag.(b28_dense) ./ Ωp))) * 1.12
y_hi = max(maximum(γ_ref), maximum(filter(isfinite, imag.(b8_trunc) ./ Ωp)), maximum(filter(isfinite, imag.(b28_dense) ./ Ωp))) * 0.85

# Panel (a): J = 8 parallel truncation (dense eigensolver held fixed)
ax1 = Axis(fig[1, 1];
    title = "(a) J = 8 (orders ≤ 3 of 16): parallel truncation",
    xlabel = "k dₚ", ylabel = "γ / Ωₚ")
lines!(ax1, kdp, γ_ref; color = :black, linewidth = 2, label = "BOPBK (exact κ∥ = 8)")
if any(isfinite, b8_unres)
    scatter!(ax1, kdp, imag.(b8_unres) ./ Ωp; color = :gray45, marker = :circle, markersize = 9,
        label = "unrestricted + dense")
else
    # Dummy point for legend + clear annotation that the branch is lost
    scatter!(ax1, [NaN], [NaN]; color = :gray45, marker = :circle, markersize = 9,
        label = "unrestricted + dense (branch lost)")
    text!(ax1, 0.04, 0.06; space = :relative, align = (:left, :bottom), fontsize = 13, color = :gray25,
        text = "unrestricted: 0/$(length(ks)) matched (branch lost)")
end
scatter!(ax1, kdp, imag.(b8_trunc) ./ Ωp; color = :dodgerblue, marker = :utriangle, markersize = 9,
    label = "moment-preserving + dense")
ylims!(ax1, y_lo, y_hi)
axislegend(ax1; position = :rt, framevisible = true, labelsize = 12.5)

# Panel (b): J = 28 large-residue cancellation (Hermite expansion held fixed)
ax2 = Axis(fig[1, 2];
    title = "(b) J = 28 (all 16 orders kept): root solver",
    xlabel = "k dₚ", ylabel = "γ / Ωₚ")
lines!(ax2, kdp, γ_ref; color = :black, linewidth = 2, label = "BOPBK (exact κ∥ = 8)")
scatter!(ax2, kdp, imag.(b28_dense) ./ Ωp; color = :gray45, marker = :circle, markersize = 9,
    label = "dense eigvals")
scatter!(ax2, kdp, imag.(b28_ea) ./ Ωp; color = :dodgerblue, marker = :utriangle, markersize = 9,
    label = "Ehrlich–Aberth (PlasmaBO)")
ylims!(ax2, y_lo, y_hi)
axislegend(ax2; position = :rt, framevisible = true, labelsize = 12.5)

save(joinpath(@__DIR__, "accuracy.png"), fig; px_per_unit = 1.5)
println("\nSaved ", joinpath(@__DIR__, "accuracy.png"))
