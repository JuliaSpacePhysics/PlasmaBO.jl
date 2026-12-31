# Changelog

## [0.3.4] - 2026-12-31

### Changed

- `BOHH` finds all roots by O(n²) Ehrlich–Aberth iteration on `det D(ω)` instead of O(n³) dense eigenvalues: ~10–50× faster and accurate at large `J` (where dense eigenvalues of kappa models could be ~10% off). Sets `retcode = Saturated` if roots may be missing; `nevals` counts `det D` evaluations ([BOHH math notes](docs/src/bohh_math.md)).

## [0.3.3] - 2026-12-30

### Deprecated

- `HermiteVDF(; alm)`: give `coefficients` of normalized Hermite polynomials instead. `HermiteVDF(; w_perp, w_para, alm).coefficients` converts existing ones.
- `HermiteVDF(model; atol)`: `BOHH` drops the roundoff-sized high orders it was for.

### Fixed

- `HermiteVDF(model)` has unit density, so that `Population(...; n)` sets the density: the truncated expansion was off by up to 6e-3 (κ = 2).
- `BOHH` drops the parallel Hermite orders whose Gaussian moments its `J` poles do not reproduce (`l > 3` at the default `J = 8`, `l > 11` at `J = 16`; see the [BOHH math notes](docs/src/bohh_math.md)), and refits the kept ones to the parallel density, drift and pressure. Results for non-Maxwellian models change, and need a larger `J` for the same orders.

## [0.3.0] - 2026-11-12

### Changed

- **Breaking**: plasmas are described with `PlasmaPopulations.jl` (its main types re-exported). `Maxwellian`, `BiKappa`, `BiKappa2`, `FluidSpecies` and the ChargedParticles/Unitful dependencies are removed; use `Population(particle, BiMaxwellian/GaussianRing/ProductBiKappa/BiKappa(...); n)`. Drifts and ring speeds are in m/s (or Unitful).
- **Breaking**: `HHSolverParam` is internal; give precomputed Hermite coefficients as `HermiteVDF(; w_perp, w_para, alm, vd_para, vr_perp)`. `BOHH` expands any non-Maxwellian model with `HermiteVDF(model)`.
- **Breaking**: kappa models are expanded about their thermal speeds instead of their kappa widths θ, so `BOHH` results for them change; pass `HermiteVDF(model; w_perp, w_para)` for the former reference.
- **Breaking**: `BOHH` expands drifting non-Maxwellian models about their drift; the expansion used to ignore it, so results change.
- **Breaking**: problems, solutions, wavevectors and branch linking come from `PlasmaDispersionBase.jl`: `solve(species, B0, kx, kz; N)` → `solve(DispersionProblem(plasma, Wavevector(kx, kz)), BOHH(; N))`, a `SurveySolution`; `solve(species, B0, ks, θs, alg)` → `solve(DispersionProblem(plasma, [box,] AngleSweep(; k = ks, theta = θs)), alg())`.
- **Breaking**: `track(sol, (k, ω))` → `track(sol, ω, Wavevector(k .* sincos(θ)...))` on a `SurveySolution`. `BranchPoint`, `SurfaceBranchPoint` and `DispersionSolution(k, θ, ω)` are removed; it follows the nearest root by `abs`.
- **Breaking**: `plot_branches` and `plot(sol, kn, ωn)` are removed; use `dispersion_diagram(sol)`.
- **Breaking**: fluid closure moved to the solver, `BOFluid(; gamma_perp, gamma_para)`.
- **Breaking**: `hermite_expansion` and `gen_fv2d` are internal; tabulate through `HermiteVDF(GridVDF(v_perp, v_para, f))`.
- **Breaking**: `polarization_ratio(v, k::Wavevector)` and `handedness(v, ω, k::Wavevector; threshold)` replace the `kx`, `kz` arguments and keywords and the defaults to parallel propagation and `ω = 1`.
- **Breaking**: `B0` is a magnitude or a vector with `ẑ` along it; a negative scalar no longer reverses the gyration sense.
- **Breaking**: `PlasmaBO.Constants` and the names `q`, `qe`, `me`, `mp`, `kb`, `c0`, `ε0`, `μ0` are removed; use `PlasmaPopulations.E_SI`, `ME_SI`, `MP_SI`, `KB_SI`, `C_SI`, `EPS0_SI`, `MU0_SI`.
- **Breaking**: `plasma_frequency(q, n, m)` and `Debye_length` are removed; use `PlasmaPopulations.plasma_frequency(particle, n)` and `PlasmaPopulations.debye_length(particle, n, T)`.
- **Breaking**: `PlasmaBO.PBK` is removed; `BOPBK` lives in `PlasmaBO`.
- **Breaking**: `BOHH` keeps only the auxiliary states the fields couple to: roots are unchanged, but the eigenvalues lying exactly on J-pole poles are no longer returned.
- **Breaking**: `BOPBK` rejects `kappa_para > 24`, where roundoff moves its roots; it used to truncate Z_κ∥ at 10 levels and spurious growth near the poles is gone.

### Added

- A `Seed` at one wavevector and `Continuation(BOHH())` find the `BOHH` root by Newton from the guess, not the nearest eigenvalue.
- Signed-density components: a `Population` may have negative `n`, enabling exact mixture-of-envelopes representation of subtracted-Maxwellian structures.
- `atol` keyword in `HermiteVDF`: thresholds grid-quadrature noise in high-order coefficients.

## [0.2.0] - 2025-12-26

### Added

- Uniform interface for multiple solver algorithms.
- Add PBK solver.

### Changed

- **Breaking**: Replace `track_dispersion_branch(es)` with `track()`, replace `solve_kinetic_dispersion` with `solve()`. 