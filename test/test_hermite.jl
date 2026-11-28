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

@testset "Hermite coefficient thresholding (atol)" begin
    # High-order expansion of a gridded Maxwellian: raw grid-quadrature noise
    # (~1e-17 of c₀₀) is amplified to ~1e-3 eigenvalue error;
    # atol thresholding restores the J-pole accuracy floor.
    B0 = 45.0e-9
    wce = q * B0 / me
    wpe = 100 * wce
    n_e = wpe^2 * me * ε0 / q^2
    α = sqrt(1.5) / 100 * c0
    T_eV = α^2 * me / (2 * q)
    table = tabulate(BiMaxwellian(; vth = α), range(0, 8α, 241), range(-8α, 8α, 481))
    e_th = HermiteVDF(table; w_perp = α, w_para = α, vd_para = 0.0, N_para = 40, N_perp = 0, atol = 1.0e-10)
    @test count(!iszero, e_th.coefficients) == 1   # pure Maxwellian → only c₀₀ survives
    plasma = Plasma(
        Population(Electron, e_th; n = n_e),
        Population(Proton, BiMaxwellian; T = T_eV, n = n_e);
        B0,
    )
    ωs = modes(plasma, Wavevector(0.0, 0.34 * wpe / c0), BOHH(; N = 2, J = 24))
    ωref = (0.09041982747948 - 0.00223551957235im) * wce   # exact Z-solver Maxwellian whistler
    @test ωs[argmin(abs.(ωs .- ωref))] ≈ ωref rtol = 1.0e-5

    # Thresholding in the Hermite basis leaves genuine high-order modes intact (unlike power-basis thresholding).
    bk = ProductBiKappa(Electron; T = 2555.0, kappa_perp = 200.0, kappa_para = 1.0)
    w_perp, w_para = kappa_widths(bk)
    @test HermiteVDF(bk; w_perp, w_para, N_para = 32, N_perp = 0, atol = 1.0e-10).coefficients ≈
        HermiteVDF(bk; w_perp, w_para, N_para = 32, N_perp = 0).coefficients
end
