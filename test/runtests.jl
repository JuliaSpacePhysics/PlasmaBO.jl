using PlasmaBO
using PlasmaPopulations: gyrofrequency, thermal_speed, debye_length, vth_perp_para, kappa_widths, pdf
using PlasmaPopulations: E_SI as q, ME_SI as me, MP_SI as mp, C_SI as c0, EPS0_SI as ε0, MU0_SI as μ0
using DoubleFloats, GenericLinearAlgebra, LinearAlgebra, SpecialFunctions
using MAT: matopen
using Test

@testset "Code quality" begin
    using Aqua
    Aqua.test_all(PlasmaBO; persistent_tasks = false)
end

# Every root at one wavevector
modes(plasma, k, alg) = solve(DispersionProblem(plasma, k), alg).omega

tabulate(d, v_perp, v_para) = GyrotropicGridVDF(v_perp, v_para, [pdf(d, x, z) for x in v_perp, z in v_para])

include("test_hermite.jl")

@testset "Umeda 2012 ring beam configuration" begin
    B0, T, e = 96.24e-9, 51, Electron
    vth = thermal_speed(e, T)
    plasma = Plasma(
        Population(e, GaussianRing(; vr_perp = 0.05 * c0, w_perp = vth, vth_para = vth, vd_para = 0.1 * c0); n = 1.0e5),
        Population(e, BiMaxwellian(; vth); n = 9.0e5);
        B0,
    )
    wce = abs(gyrofrequency(e, B0))
    kn = 1 / debye_length(e, 1.0e6, T)
    θ = deg2rad(40)

    ωs = modes(plasma, Wavevector(; k = 0.03kn, theta = θ), BOHH(; N = 6, J = 12))
    @test filter(ω -> isfinite(ω) && imag(ω) > 0.001 * wce, ωs) ./ wce ≈ [0.6229290799953453 + 0.15687749193741884im]

    @testset "Dispersion Curve Scan" begin
        sweep = AngleSweep(; k = collect(0.01:0.05:0.3) .* kn, theta = θ)
        seeds = [(0.1 * kn, (2.32 + 0.33im) * wce), (0.1 * kn, (3.27 + 0.13im) * wce), (0.2 * kn, (3.17 + 0.23im) * wce)]
        all_roots = solve(DispersionProblem(plasma, sweep), BOHH(; N = 6))
        branches = [track(all_roots, ω, Wavevector(; k, theta = θ)) for (k, ω) in seeds]
        @test [maximum(imag, b.omega) for b in branches] ≈ [5425.78665660744, 1740.4141552857307, 5425.78665660744]
    end
end

@testset "Fluid vs Kinetic: cold plasma limit" begin
    B0, n, T = 1.0e-8, 1.0e6, 0.01
    plasma = Plasma(Population(Electron, BiMaxwellian; T, n), Population(Proton, BiMaxwellian; T, n); B0)
    k = Wavevector(; k = 1.0, theta = deg2rad(45))
    # light waves, near ±ck
    em(alg) = sort(filter(ω -> isfinite(ω) && abs(real(ω)) > 1.0e8, modes(plasma, k, alg)); by = real)
    fluid_em, kinetic_em = em(BOFluid()), em(BOHH(; N = 2, J = 8))
    @test length(fluid_em) == length(kinetic_em) == 4
    @test fluid_em[1:2] ≈ kinetic_em[1:2] rtol = 1.0e-6
end

@testset "BOFluid: warm drifting species, parallel longitudinal modes, B0 = $B0" for B0 in (1.0e-6, 0.0)
    n, k = 1.0e12, 1.0e-1
    e, p = Electron, Proton
    plasma = Plasma(
        Population(e, BiMaxwellian(e; T = 100.0, vd_para = 1.0e6); n),
        Population(p, BiMaxwellian(p; T = 10.0, vd_para = -1.0e5); n); B0
    )
    γ = (3.0, 1.0)
    ωs = modes(plasma, Wavevector(0.0, k), BOFluid(; gamma_para = γ))
    # 1 = Σ ωp² / ((ω - k vd)² - γ k² T/m), T = m vth²/2
    terms(ω) = map(plasma.populations, γ) do s, γs
        (; q, m) = s.particle
        s.n * q^2 / (ε0 * m) / ((ω - k * s.vdf.vd_para)^2 - γs * k^2 * vth_perp_para(s.vdf)[2]^2 / 2)
    end
    residual(ω) = abs(1 - sum(terms(ω))) / (1 + sum(abs, terms(ω)))
    @test count(ω -> residual(ω) < 1.0e-8, ωs) == 4
    @test_throws ArgumentError modes(plasma, Wavevector(0.0, k), BOFluid(; gamma_para = [3.0]))
end

@testset "BOFluid: pressure anisotropy needs B0" begin
    plasma = Plasma(Population(Proton, BiMaxwellian; T_perp = 2.0, T_para = 1.0, n = 1.0e12); B0 = 0.0)
    @test_throws ArgumentError modes(plasma, Wavevector(0.0, 1.0e-1), BOFluid())
end

@testset "BOFluid: firehose threshold, low-k parallel Alfvén wave" begin
    B0, n, k = 1.0e-8, 1.0e6, 1.0e-9  # k dᵢ ≈ 2e-4
    p, e = Proton, Electron
    for (T_perp, T_para) in ((1000.0, 250.0), (250.0, 1000.0))  # β∥ - β⊥ ≈ ∓3: stable, unstable
        plasma = Plasma(Population(p, BiMaxwellian(p; T_perp, T_para); n), Population(e, BiMaxwellian(e; T = 1.0); n); B0)
        ρ = n * (mp + me)
        ω = k * sqrt(complex(B0^2 / (μ0 * ρ) + n * (T_perp - T_para) * q / ρ))
        ωs = modes(plasma, Wavevector(0.0, k), BOFluid())
        @test minimum(abs, ωs .- ω) ≤ 1.0e-3 * abs(ω)
    end
end

@testset "Astfalk 2017 firehose instability" begin
    B0 = 0.1
    θ = deg2rad(45)
    n = 5.0e19

    p = Proton
    proton = ProductBiKappa(p; T_perp = 993.367, T_para = 1986.734, kappa_perp = 5.5, kappa_para = 5.5)
    w_perp, w_para = kappa_widths(proton)
    hermite = HermiteVDF(proton; w_perp, w_para)

    # BO's (Matlab) expansion of the same distribution, as coefficients of powers
    fvc = matopen(file -> read(file, "fvc"), joinpath(@__DIR__, "firehose_Astfalk17_fvceff1.mat"))
    @test [hermite.w_perp, hermite.w_para] ≈ [fvc["vtp"], fvc["vtz"]]
    # Compare the shape independently of its overall density
    alm = PlasmaBO._power_coefficients(hermite.coefficients)
    @test alm ./ alm[1, 1] ≈ fvc["alm"] ./ fvc["alm"][1, 1] rtol = 1.0e-4

    given = @test_deprecated HermiteVDF(; w_perp, w_para, alm = fvc["alm"])
    @test given.coefficients ./ given.coefficients[1, 1] ≈ hermite.coefficients ./ hermite.coefficients[1, 1] rtol = 1.0e-4

    kn = 31.0613
    k = kn / 4
    wci = gyrofrequency(p, B0)
    plasma = Plasma(Population(p, hermite; n), Population(Electron, BiMaxwellian; T = 496.683, n); B0)
    ωs = modes(plasma, Wavevector(; k, theta = θ), BOHH(; N = 2, J = 24))
    ω_unstable = filter(ω -> isfinite(ω) && imag(ω) > 0.001 * wci, ωs)
    @test imag.(ω_unstable ./ wci) ≈ [0.062373877285804444] rtol = 1.0e-3
end

@testset "Signed-density mixture (electron-deficit hole)" begin
    # Core Maxwellian minus a drifting-Maxwellian hole at v∥ = −v_cut: the sunward-deficit whistler
    # instability. ω_pe/|Ω_e| = 100, β_c = 1.5, v_cut/α_c = 2, hole width 0.5α_c, full depth.
    # The reference is an exact Z-function solver's root for the same signed components.
    B0 = 45.0e-9
    wce = q * B0 / me
    wpe = 100 * wce
    n_e = wpe^2 * me * ε0 / q^2
    η = 0.5^3 * exp(-4.0)
    n_c = n_e / (1 - η)
    n_h = η * n_c
    α = sqrt(1.5 * n_e / n_c) / 100 * c0
    vcut = 2.0 * α
    uc = -η * vcut
    Tc_eV = α^2 * me / (2 * q)
    Th_eV = (0.5 * α)^2 * me / (2 * q)
    e, p = Electron, Proton
    plasma = Plasma(
        Population(e, BiMaxwellian; T = Tc_eV, vd_para = uc, n = n_c),
        Population(e, BiMaxwellian; T = Th_eV, vd_para = -vcut, n = -n_h),   # negative density
        Population(p, BiMaxwellian; T = Tc_eV, n = n_e);
        B0,
    )
    ωs = modes(plasma, Wavevector(0.0, 0.34 * wpe / c0), BOHH(; N = 2, J = 24))
    ωref = (0.0931854 + 0.00799049im) * wce
    @test ωs[argmin(abs.(ωs .- ωref))] ≈ ωref rtol = 1.0e-5
end

@testset "B0 given as a vector" begin
    sp = (Population(Proton, BiMaxwellian(; vth = 1.0e5); n = 5.0e6), Population(Electron, BiMaxwellian(; vth = 4.0e6); n = 5.0e6))
    M(B0) = dispersion_matrix(Plasma(sp...; B0), Wavevector(1.0e-6, 2.0e-6), BOHH())
    @test M([3.0e-9, 0.0, 4.0e-9]) ≈ M(5.0e-9)
end

@testset "Arbitrary-precision solve" begin
    N, J = 1, 4
    # unit gyro- and plasma frequency, unit thermal speeds
    unit(::Type{T}) where {T} = Plasma(
        Population(Particle(; q = one(T), m = one(T)), HermiteVDF(; w_perp = one(T), w_para = one(T), coefficients = ones(T, 1, 1)); n = T(ε0));
        B0 = one(T),
    )

    # LAPACK for Float32/Float64, GenericLinearAlgebra for Double64/BigFloat
    slv(::Type{T}) where {T} = modes(unit(T), Wavevector(T(0.2), T(0.1)), BOHH(; N, J))
    ω32 = slv(Float32)
    ωd = slv(Double64)
    ωbig = setprecision(() -> slv(BigFloat), 128)
    @test eltype(ω32) === ComplexF32 && all(isfinite, ω32)
    @test eltype(ωd) === Complex{Double64} && all(isfinite, ωd)
    @test eltype(ωbig) === Complex{BigFloat} && all(isfinite, ωbig)
    @test all(isfinite, dispersion_matrix(unit(Float32), Wavevector(0.0f0, 0.1f0), BOHH(; N, J)))

    # Roots converge to the 256-bit reference much faster in extended precision.
    ωref = setprecision(() -> slv(BigFloat), 256)
    err(ω) = maximum(z -> minimum(abs.(Complex{BigFloat}.(ω) .- z)) / max(abs(z), 1), ωref)
    @test err(ωd) < err(slv(Float64)) * big"1e-8"

    # BOFluid: same generic path; precision follows wave-parameter promotion.
    fluid(::Type{T}, B0) where {T} = Plasma(
        Population(Particle(; q = T(q), m = T(mp)), BiMaxwellian(; vth = T(1.0e4)); n = one(T));
        B0,
    )
    @test eltype(modes(fluid(Float64, big"1"), Wavevector(big"0.2", big"0.1"), BOFluid())) === Complex{BigFloat}
    @test eltype(modes(fluid(Float32, 1.0f0), Wavevector(0.2f0, 0.1f0), BOFluid())) === ComplexF32

    # BOPBK assembly only: its Double64/BigFloat eigensolve convergence is a separate concern of the BiKappa kernel
    bk(B0) = Plasma(Population(Electron, ProductBiKappa; T = 2555.0, kappa_perp = 200.0, kappa_para = 1.0, n = 1.0e6); B0)
    pbk(T) = dispersion_matrix(bk(T(1.0e-6)), Wavevector(T(1.0e-7), T(2.0e-7)), BOPBK(; N = 1))
    @test eltype(pbk(Double64)) === Complex{Double64}
    @test eltype(setprecision(() -> pbk(BigFloat), 128)) === Complex{BigFloat}
end

@testset "PBK Solver" begin
    B0, n, e = 1.0e-6, 2.43e6, Electron
    electron = ProductBiKappa(e; T = 2555.0, kappa_perp = 200.0, kappa_para = 1.0)
    wce = abs(gyrofrequency(e, B0))
    kn = wce / kappa_widths(electron)[1]  # 1/ρce
    ks = range(1.0e-4, 0.3; length = 80) .* kn
    sol_pbk = link(solve(DispersionProblem(Plasma(Population(e, electron; n); B0), AngleSweep(; k = ks, theta = deg2rad(30))), BOPBK()))
    @test all(b -> size(b.omega) == (80,), sol_pbk)
    @test maximum(b -> real(b.omega[end]), filter(b -> isfinite(b.omega[end]), sol_pbk)) / wce ≈ 3.0667420557507734

    # Root from VlasovMaxwellDispersion's exact Z_κ∥; the plasma is stable, and mirror-symmetric in k∥ without drift.
    bk(κz; vd = 0.0) = Plasma(
        Population(Proton, ProductBiKappa(; vth_perp = 3.0e4, vth_para = 2.5e4, kappa_perp = 40.0, kappa_para = κz, vd_para = vd); n = 5.0e6),
        Population(Electron, ProductBiKappa(; vth_perp = 2.0e6, vth_para = 2.0e6, kappa_perp = 40.0, kappa_para = κz); n = 5.0e6);
        B0 = 1.0e-8
    )
    at(θ) = Wavevector(; k = 2.0e-5, theta = deg2rad(θ))
    for θ in (30, 150)
        ωs = modes(bk(12), at(θ), BOPBK(; N = 3)) ./ gyrofrequency(Proton, 1.0e-8)
        @test minimum(ω -> abs(ω - (0.6536868 - 0.1972993im)), ωs) < 1.0e-5
        @test maximum(imag, ωs) < 1.0e-6
    end
    # Reversing k∥ and the drift together is a mirror image
    ω1, ω2 = modes(bk(4; vd = 3.0e4), at(150), BOPBK()), modes(bk(4; vd = -3.0e4), at(30), BOPBK())
    @test all(ω -> minimum(abs, ω2 .- ω) ≤ 1.0e-8 * maximum(abs, ω1), ω1)
    @test_throws ArgumentError dispersion_matrix(bk(25), at(30), BOPBK())
end

@testset "Negative density subtracts a population" begin
    e, B0, n = Electron, 1.0e-6, 2.43e6
    T = 2555.0
    kx, kz = 1.0e-3, 2.0e-3
    for (vdf, alg) in (
            (ProductBiKappa(e; T, kappa_perp = 200.0, kappa_para = 1.0), BOPBK),
            (BiMaxwellian(e; T), BOFluid),
            (BiMaxwellian(e; T), BOHH),
        )
        ref = modes(Plasma(Population(e, vdf; n); B0), Wavevector(kx, kz), alg())
        split = modes(Plasma(Population(e, vdf; n = 2n), Population(e, vdf; n = -n); B0), Wavevector(kx, kz), alg())
        @test all(ω -> minimum(abs, split .- ω) ≤ 1.0e-5 * maximum(abs, ref), ref)
    end
end

@testset "BOHH finds the whole spectrum of its matrix" begin
    e, p, n, B0 = Electron, Proton, 5.0e6, 1.0e-8
    plasmas = (
        Plasma(Population(p, BiMaxwellian; T_perp = 200.0, T_para = 100.0, n), Population(e, BiMaxwellian; T = 100.0, n); B0),
        Plasma(
            Population(p, BiMaxwellian; T = 100.0, n = 0.9n), Population(p, BiMaxwellian; T = 100.0, vd_para = 5.0e5, n = 0.1n),
            Population(e, BiMaxwellian; T = 100.0, n); B0
        ),
    )
    for plasma in plasmas, θ in (0, 45, 89, 90), kd in (0.1, 1.0)
        k = Wavevector(; k = kd * gyrofrequency(p, B0) / 1.0e5, theta = deg2rad(θ))
        ωs, ref = modes(plasma, k, BOHH()), eigvals(dispersion_matrix(plasma, k, BOHH()))
        near(a, b) = all(z -> minimum(abs, b .- z) < 1.0e-4 * max(abs(z), gyrofrequency(p, B0)), a)
        @test length(ωs) == length(ref) && near(ref, ωs) && near(ωs, ref)
    end
    # Nearly perpendicular, each harmonic's poles and roots cluster, and drifting species' harmonics merge
    isotropic = Plasma(Population(p, BiMaxwellian; T = 100.0, n), Population(e, BiMaxwellian; T = 100.0, n); B0)
    @test maximum(imag, modes(isotropic, Wavevector(1.0e-6, 1.0e-12), BOHH())) < 1.0e-7 * gyrofrequency(p, B0)
    for k_para in (6.0e-22, 1.0e-20)
        @test solve(DispersionProblem(plasmas[2], Wavevector(1.0e-5, k_para)), BOHH()).retcode == ReturnCode.Success
    end
end

@testset "BOHH roots keep their digits at large J" begin
    B0 = 1.0e-8
    pk(vp, vz) = HermiteVDF(ProductBiKappa(; vth_perp = vp, vth_para = vz, kappa_perp = 40, kappa_para = 8))
    plasma = Plasma(Population(Proton, pk(3.0e4, 2.5e4); n = 5.0e6), Population(Electron, pk(2.0e6, 2.0e6); n = 5.0e6); B0)
    k = Wavevector(; k = 2.0e-5, theta = deg2rad(30))
    alg = BOHH(; N = 1, J = 28)
    ωd = ComplexF64.(eigvals(dispersion_matrix(Plasma(plasma.populations...; B0 = Double64(B0)), Wavevector(Double64.((k.k_perp, k.k_para))...), alg)))
    ref = ωd[argmin(abs.(ωd .- 0.62 .+ 0.18im))]   # damped ion mode, ≈ (0.65 - 0.19i) Ωp
    # Float64 `eigvals` of the same matrix is 3-20% off, depending on the BLAS build
    @test minimum(ω -> abs(ω - ref), modes(plasma, k, alg)) < 1.0e-4 * abs(ref)
    # Newton from 15% off, over a third of the way to the next root: undamped Newton leaves for it from some directions.
    @test all(θ -> abs(refine(DispersionProblem(plasma, k), ref * (1 + 0.15cis(θ)), alg).omega - ref) < 1.0e-4 * abs(ref), (0:11) .* (π / 6))
end

@testset "Sweeps and boxes" begin
    e = Electron
    plasma = Plasma(Population(e, BiMaxwellian; T = 100.0, n = 1.0e6); B0 = 1.0e-6)
    k, θ = 1.0e-3, deg2rad(30)
    alg = BOHH()
    cartesian = modes(plasma, Wavevector(; k, theta = θ), alg)
    polar = only(solve(DispersionProblem(plasma, AngleSweep(; k = [k], theta = θ)), alg).omega)
    @test all(ω -> minimum(abs, polar .- ω) ≤ 1.0e-6 * maximum(abs, cartesian), cartesian)
    box = (-1.0e5 - 1.0e5im, 1.0e5 + 1.0e3im)
    inbox = solve(DispersionProblem(plasma, box, Wavevector(; k, theta = θ)), alg).omega
    inside(ω) = -1.0e5 ≤ real(ω) ≤ 1.0e5 && -1.0e5 ≤ imag(ω) ≤ 1.0e3
    @test !isempty(inbox) && all(inside, inbox)
    @test all(ω -> minimum(abs, inbox .- ω) ≤ 1.0e-6 * abs(ω), filter(inside, cartesian))
end

@testset "BOFluid takes a ring's pressure from its second moment" begin
    ring = GaussianRing(; vr_perp = 1.0e6, w_perp = 1.0e6, vth_para = 1.0e6)
    vth_perp, vth_para = vth_perp_para(ring)
    M(d) = dispersion_matrix(Plasma(Population(Electron, d; n = 1.0e6); B0 = 1.0e-6), Wavevector(1.0e-3, 2.0e-3), BOFluid())
    @test M(ring) ≈ M(BiMaxwellian(; vth_perp, vth_para))
end

@testset "Exactly perpendicular propagation" begin
    e, p = Electron, Proton
    B0, n = 1.0e-5, 1.0e12
    warm = Plasma(Population(e, BiMaxwellian(e; T = 1.0, vd_para = 1.0e4); n), Population(p, BiMaxwellian(p; T = 1.0); n); B0)
    kappa = Plasma(Population(e, ProductBiKappa(e; T = 2555.0, kappa_perp = 4.5, kappa_para = 3, loss_cone = 1.0, vd_para = 1.0e6); n = 2.43e6); B0 = 1.0e-6)
    kx = 0.1

    # The roots are continuous into k∥ = 0; BOPBK's matrix is not, as it scales its chains by k∥
    for (plasma, alg) in ((warm, BOHH()), (kappa, BOPBK(; N = 1)))
        @test all(isfinite, dispersion_matrix(plasma, Wavevector(kx, 0.0), alg))
        ω0, ω1 = modes(plasma, Wavevector(kx, 0.0), alg), modes(plasma, Wavevector(kx, 1.0e-10 * kx), alg)
        @test all(ω -> minimum(abs, ω1 .- ω) ≤ 1.0e-7 * maximum(abs, ω0), ω0)
    end

    # O-mode: ω² = ωp² + c²k² for kρ ≪ 1
    ωp2 = n * q^2 / ε0 * (1 / me + 1 / mp)
    ωs = modes(warm, Wavevector(kx, 0.0), BOHH())
    @test minimum(abs.(ωs .- sqrt(ωp2 + (c0 * kx)^2))) / sqrt(ωp2) < 1.0e-3

    # Undamped modes at kρ = 1.5, ωpe/ωce ≈ 2; the references are VlasovMaxwellDispersion.jl's roots [ω/ωce]
    B0, n, T = 1.0e-6, 3.9e7, 100.0
    wce = abs(gyrofrequency(e, B0))
    k = Wavevector(1.5 * wce / thermal_speed(e, T), 0.0)
    for (vdf, alg, roots) in (
            (BiMaxwellian, BOHH(; N = 8), (1.34938, 2.40623, 3.18098)),
            (ProductBiKappa, BOPBK(; N = 8), (1.39918, 2.39876, 3.15771)),
        )
        kw = vdf === BiMaxwellian ? (;) : (; kappa_perp = 4.0, kappa_para = 4)
        plasma = Plasma(Population(e, vdf; T, n, kw...), Population(p, vdf; T, n, kw...); B0)
        ωs = modes(plasma, k, alg) ./ wce
        @test all(ω -> minimum(abs.(ωs .- ω)) < 3.0e-4, roots)
    end
end

@testset "Exactly parallel propagation" begin
    # The matrix is continuous into k⊥ = 0, where some S integrals diverge
    e = Electron
    plasma = Plasma(Population(e, ProductBiKappa(e; T = 2555.0, kappa_perp = 4.5, kappa_para = 3, loss_cone = 1.0, vd_para = 1.0e6); n = 2.43e6); B0 = 1.0e-6)
    kz = 1.0e-3
    M0 = dispersion_matrix(plasma, Wavevector(0.0, kz), BOPBK())
    M1 = dispersion_matrix(plasma, Wavevector(1.0e-10 * kz, kz), BOPBK())
    @test all(isfinite, M0)
    @test all(isapprox.(M0, M1; rtol = 1.0e-7, atol = 1.0e-10 * maximum(abs, M0)))
end

@testset "GyrotropicGridVDF through BOHH" begin
    B0, n = 0.1, 5.0e19
    p, e = Proton, Electron
    k = Wavevector(; k = 31.0613 / 4, theta = deg2rad(45))
    wci = gyrofrequency(p, B0)
    table(d, (w_perp, w_para), vd = 0.0) = tabulate(d, range(0, 12w_perp, 241), range(vd - 12w_para, vd + 12w_para, 481))
    growth(proton, electron) =
        maximum(imag, filter(isfinite, modes(Plasma(Population(p, proton; n), Population(e, electron; n); B0), k, BOHH(; N = 2, J = 24)))) / wci

    # A tabulated drifting bi-Maxwellian against the same model solved exactly
    electron = BiMaxwellian(e; T = 496.683)
    maxwellian = BiMaxwellian(p; T_perp = 993.367, T_para = 1986.734, vd_para = 1.0e5)
    @test growth(table(maxwellian, vth_perp_para(maxwellian), 1.0e5), electron) ≈ growth(maxwellian, electron) rtol = 1.0e-2

    # A tabulated kappa expands like its model; the reference is VlasovMaxwellDispersion.jl's susceptibility
    kappa = ProductBiKappa(p; T_perp = 993.367, T_para = 1986.734, kappa_perp = 6.0, kappa_para = 6)
    tabulated = growth(table(kappa, vth_perp_para(kappa)), electron)
    @test tabulated ≈ growth(kappa, electron) rtol = 1.0e-2
    @test tabulated ≈ 0.06314 rtol = 0.02
end

include("test_polarization.jl")
