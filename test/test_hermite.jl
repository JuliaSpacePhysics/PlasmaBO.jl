@testset "Hermite expansion" begin
    # Product bi-kappa, against BO's power-series coefficients.
    bk = ProductBiKappa(Electron; T = 2555.0, kappa_perp = 200.0, kappa_para = 1.0)
    w_perp, w_para = kappa_widths(bk)
    ref = HermiteVDF(; w_perp, w_para, coefficients = ones(1, 1))
    samples = PlasmaBO._samples(bk, ref)
    alm = PlasmaBO._power_coefficients(PlasmaBO.hermite_coefficients(samples..., ref; N_para = 8, N_perp = 8))
    @test size(alm) == (9, 9)
    @test alm[1, 1] ≈ 1.1212568413581592 rtol = 1.0e-12
    @test alm[3, 1] ≈ -0.9261761839734545 rtol = 1.0e-12
    @test alm[1, 3] ≈ -0.005606240127199738 rtol = 1.0e-10
    @test alm[3, 3] ≈ 0.004630844509415841 rtol = 1.0e-10
    @test alm[5, 5] ≈ 0.001927003106303287 rtol = 1.0e-10
end

@testset "pdf of a HermiteVDF" begin
    m = ProductBiKappa(; vth_perp = 2.0e5, vth_para = 3.0e5, kappa_perp = 5.5, kappa_para = 5.5, vd_para = 1.0e5)
    h = HermiteVDF(m)
    vp, vz = [0.0, 1.0e5], [-1.0e5, 2.0e5]
    @test pdf.(h, vp, vz') == pdf(h).(vp, vz')
    @test pdf(h).(vp, vz') ≈ pdf.(m, vp, vz') rtol = 1.0e-3
    @test pdf(h)([6.0e4, -8.0e4, 2.0e5]) == pdf(h, [6.0e4, -8.0e4, 2.0e5]) ≈ pdf(h, 1.0e5, 2.0e5)
    @test iszero(pdf(h, Inf, 0.0)) && isnan(pdf(h, Inf, NaN))
    @test_throws "w_perp, w_para > 0" HermiteVDF(Cold())

    # A loss cone is a finite series about θ⊥, so N_perp = 2j matches N_perp = 16 in BOHH
    cone = DoryGuestHarris(; vth_perp = 2.0e5, vth_para = 3.0e5, loss_cone = 2)
    @test pdf(HermiteVDF(cone), 1.5e5, 1.0e5) ≈ pdf(cone, 1.5e5, 1.0e5) rtol = 1.0e-10
    p_cone(N_perp) = Plasma(Population(Electron, HermiteVDF(cone; N_para = 0, N_perp); n = 1.0e7); B0 = 1.0e-6)
    k_cone = Wavevector(1.0e-4, 1.0e-4)
    @test sort(modes(p_cone(4), k_cone, BOHH(; N = 2, J = 8)); by = real) ≈
        sort(modes(p_cone(16), k_cone, BOHH(; N = 2, J = 8)); by = real) rtol = 1.0e-10

    # A Gaussian about its own reference is one term at any order
    g = GaussianRing(; vr_perp = 0.5, w_perp = 1.0, vth_para = 1.0)
    @test HermiteVDF(g; N_perp = 4, N_para = 0).coefficients == ones(1, 1)

    # Far in a ring's tail, where exp(-ζ²) underflows and hₙ(√2 ζ) overflows in Float32
    g32 = GaussianRing(; vr_perp = 10.0f0, w_perp = 1.0f0, vth_para = 1.0f0)
    tail = HermiteVDF(g32; w_perp = 1.1f0, N_perp = 40, N_para = 0)
    @test pdf(tail, -10.0f0, 0.0f0) == pdf(tail, 10.0f0, 0.0f0)
    @test pdf(tail, 10.0f0, 0.0f0) ≈ pdf(g32, 10.0f0, 0.0f0) rtol = 1.0e-4
    @test isfinite(pdf(tail, 100.0f0, 0.0f0))

    # An expanded model has unit density, also about a ring that is not its own
    ring = HermiteVDF(GaussianRing(; vr_perp = 5.0e5, w_perp = 1.0e5, vth_para = 2.0e5, vd_para = -3.0e5); w_perp = 1.5e5, w_para = 2.5e5, vd_para = -2.0e5, vr_perp = 4.0e5)
    v_perp, v_para = range(0, 2.5e6, 1001), range(-3.0e6, 3.0e6, 1201)
    @test 2π * step(v_perp) * step(v_para) * sum(pdf(ring, x, z) * x for x in v_perp, z in v_para) ≈ 1 rtol = 1.0e-6
    @test HermiteVDF(; w_perp = 1.0, w_para = 1.0, coefficients = [2.0;;]).coefficients == [2.0;;]
end

@testset "A table is integrated on its own nodes" begin
    m = ProductBiKappa(; vth_perp = 1.0, vth_para = 1.3, kappa_perp = 5.5, kappa_para = 5.5, vd_para = 0.4)
    kw = (; w_perp = 1.0, w_para = 1.3, vd_para = 0.4, N_para = 12, N_perp = 12)
    ref = HermiteVDF(m; kw...).coefficients
    for v_perp in (0:0.25:12, 0.125:0.25:12)   # node- and cell-centered
        table = tabulate(m, v_perp, -14:0.25:14)
        @test HermiteVDF(table; kw...).coefficients ≈ ref rtol = 1.0e-9
    end
end

@testset "BOHH drops parallel orders its poles cannot reproduce" begin
    # The Gaussian moments each J-pole set reproduces, as docs/src/bohh_math.md lists them
    @test [PlasmaBO.get_jpole_coefficients(J).n_moments for J in (4, 6, 8, 10, 12, 16, 20, 24, 28, 32)] == [3, 5, 6, 8, 12, 14, 20, 24, 28, 19]

    unit(c; w_para = one(eltype(c))) = let T = eltype(c)
        Plasma(Population(Particle(; q = one(T), m = one(T)), HermiteVDF(; w_perp = one(T), w_para, coefficients = reshape(c, :, 1)); n = T(ε0)); B0 = T(2))
    end

    # Truncation keeps density, drift and pressure at every v⊥, also of a series without density
    kappa = HermiteVDF(ProductBiKappa(; vth_perp = 1.0, vth_para = 1.3, kappa_perp = 5.5, kappa_para = 5.5, vd_para = 0.4))
    massless = HermiteVDF(; w_perp = 1.0, w_para = 1.0, coefficients = reshape([-sqrt(3 / 8), 0, 0, 0, 1], :, 1))
    moments(h) = [sum(z^k * pdf(h, x, z) for z in -15:0.05:15) for k in 0:2, x in (0.0, 0.7, 1.5)]
    for h in (kappa, massless)
        t = HermiteVDF(h.w_perp, h.w_para, h.vd_para, h.vr_perp, PlasmaBO._truncate_parallel(h.coefficients, 3, Float64))
        @test size(t.coefficients, 1) == 4
        @test moments(t) ≈ moments(h) rtol = 1.0e-10
    end

    # f/f₀ = 4ζ⁴/3, whose l = 4 row holds 1/4 of the density: at k = 0 the oscillation is still at ωp. It warns once
    # per expansion, so again for another plasma.
    quartic = [1 / 4, 0, 1 / √2, 0, 1 / √6]
    @test_logs (:warn, r"from order 4 to 3") (:warn, r"from order 4 to 3") for w in (1.0, 1.0, 2.0)
        @test minimum(abs, modes(unit(quartic; w_para = w), Wavevector(0.0, 0.0), BOHH(; N = 0)) .- 1) < 1.0e-10
    end

    # High-order quadrature noise in a gridded Maxwellian is silently dropped, keeping the whistler root accurate.
    B0 = 45.0e-9
    wce = q * B0 / me
    wpe = 100 * wce
    n_e = wpe^2 * me * ε0 / q^2
    α = sqrt(1.5) / 100 * c0
    T_eV = α^2 * me / (2 * q)
    table = tabulate(BiMaxwellian(; vth = α), range(0, 8α, 241), range(-8α, 8α, 481))
    e_th = HermiteVDF(table; w_perp = α, w_para = α, vd_para = 0.0, N_para = 40, N_perp = 0)
    plasma = Plasma(
        Population(Electron, e_th; n = n_e),
        Population(Proton, BiMaxwellian; T = T_eV, n = n_e);
        B0,
    )
    ωs = @test_logs modes(plasma, Wavevector(0.0, 0.34 * wpe / c0), BOHH(; N = 2, J = 24))
    ωref = (0.09041982747948 - 0.00223551957235im) * wce   # exact Z-solver Maxwellian whistler
    @test ωs[argmin(abs.(ωs .- ωref))] ≈ ωref rtol = 1.0e-5

    high = unit([1.0; zeros(25); 0.1])
    @test_logs (:warn, r"to 16; J = 28 keeps up to order 25") modes(high, Wavevector(0.0, 0.0), BOHH(; N = 0, J = 32))
    @test_logs (:warn, r"to 25$") modes(high, Wavevector(0.0, 0.0), BOHH(; N = 0, J = 28))

    @test_logs (:warn, r"Maxwellian moments") @test any(isfinite, modes(unit(Float32.(quartic)), Wavevector(0.0f0, 0.0f0), BOHH(; N = 0, J = 24)))

    # Non-Maxwellian benchmark (Cattaert 2007 geometry, κ∥ = 4): converges toward BOPBK on R-X and O without spurious growth.
    pbk = ProductBiKappa(Electron; T = 2555.0, kappa_perp = 200.0, kappa_para = 4.0)
    pbk_plasma = Plasma(Population(Electron, pbk; n = 2.43e6); B0 = 1.0e-6)
    wce_k = abs(gyrofrequency(Electron, 1.0e-6))
    k_pbk = Wavevector(; k = 0.1 * wce_k / vth_perp_para(pbk)[1], theta = deg2rad(30))
    ref_roots = modes(pbk_plasma, k_pbk, BOPBK(; N = 4))
    refs = [ref_roots[argmin(abs.(ref_roots .- f * wce_k))] for f in (1.37, 1.07)]
    err_J = map((8, 16, 24)) do J
        ωs = J < 24 ? (@test_logs (:warn, r"truncates") modes(pbk_plasma, k_pbk, BOHH(; N = 4, J))) :
            (@test_logs modes(pbk_plasma, k_pbk, BOHH(; N = 4, J)))
        @test maximum(imag, ωs) / wce_k < 1.0e-2
        maximum(r -> minimum(abs, ωs .- r), refs) / wce_k
    end
    @test 1.0e-3 > err_J[1] > err_J[2] > err_J[3]
end
