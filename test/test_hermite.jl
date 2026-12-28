@testset "Hermite expansion" begin
    # Product bi-kappa, against BO's power-series coefficients.
    bk = ProductBiKappa(Electron; T = 2555.0, kappa_perp = 200.0, kappa_para = 1.0)
    w_perp, w_para = kappa_widths(bk)
    r = HermiteVDF(bk; w_perp, w_para, N_para = 8, N_perp = 8)
    alm = PlasmaBO._power_coefficients(r.coefficients)
    @test size(alm) == (9, 9)
    @test alm[1, 1] ≈ 1.1212568413581592 rtol = 1.0e-12
    @test alm[3, 1] ≈ -0.9261761839734545 rtol = 1.0e-12
    @test alm[1, 3] ≈ -0.005606240127199738 rtol = 1.0e-10
    @test alm[3, 3] ≈ 0.004630844509415841 rtol = 1.0e-10
    @test alm[5, 5] ≈ 0.001927003106303287 rtol = 1.0e-10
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
    e_vdf = HermiteVDF(BiMaxwellian(; vth = α); N_para = 40, N_perp = 0, atol = 1.0e-10)
    @test count(!iszero, e_vdf.coefficients) == 1   # pure Maxwellian → only c₀₀ survives
    plasma = Plasma(
        Population(Electron, e_vdf; n = n_e),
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
