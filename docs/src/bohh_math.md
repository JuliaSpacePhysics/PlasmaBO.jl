# Hermite–Hermite solver (`BOHH`)

`HermiteVDF` expands a gyrotropic distribution $f(v_\perp, v_\|)$ about a Gaussian ring $f_0(v_\perp, v_\|) = f_0(v_{r\perp}, v_{d\|})\,e^{-\zeta^2 - \chi^2}$:

```math
f(v_\perp, v_\|) = f_0(v_\perp, v_\|) \sum_{l=0}^{N_\|}\sum_{m=0}^{N_\perp} c_{lm}\, h_l(\sqrt{2}\zeta)\, h_m(\sqrt{2}\chi)
= f_0(v_{r\perp}, v_{d\|}) \sum_{l=0}^{N_\|}\sum_{m=0}^{N_\perp} c_{lm}\, \psi_l(\zeta)\, \psi_m(\chi),
```

where $\zeta = (v_\| - v_{d\|})/w_\|$, $\chi = (v_\perp - v_{r\perp})/w_\perp$, $h_n = H_n/\sqrt{2^n n!}$ are the physicists' Hermite polynomials normalized so $\frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty} h_m(x)h_n(x)e^{-x^2}\,dx = \delta_{mn}$ (making coefficients $c_{lm}$ directly comparable across orders), and $\psi_n(x) = h_n(\sqrt{2}x)e^{-x^2}$ are Hermite functions.

## Why Hermite functions?

The Hermite functions $\{\psi_n\}$ form a complete orthogonal basis of $L^2(\mathbb{R})$ with uniform norm $\lVert \psi_n \rVert_{L^2}^2 = \sqrt{\pi/2}$. The series converges in $L^2(\mathbb{R}^2)$ as $N_\|, N_\perp \to \infty$ for any $f \in L^2$ and any reference parameters $w_\|, w_\perp > 0$, $v_{r\perp} \ge 0$; at finite $(N_\|, N_\perp)$, matching $f_0$ to the bulk shift and thermal widths keeps truncation error small.

- **Over generic bases (Fourier, splines, polynomials):** the Gaussian factor $e^{-\zeta^2}$ reduces the parallel velocity integral analytically to the plasma dispersion function $Z(\xi)$, enabling $J$-pole matrix linearization. In $v_\perp$, Hermite functions of $\chi$ represent shifted rings ($v_{r\perp} > 0$) without the high radial orders needed by Laguerre polynomials in $v_\perp^2$, while $e^{-\chi^2}$ localizes the perpendicular Bessel integrals.
- **Over the unscaled (Grad) basis $h_n(\zeta)e^{-\zeta^2}$:** projecting onto $h_n(\zeta)$ requires $\int f^2 e^{\zeta^2}\,d\zeta < \infty$, which diverges for heavy-tailed distributions (such as kappa VDFs) or narrow $w$. Scaling by $\sqrt{2}$ gives $L^2(\mathbb{R})$ convergence for all square-integrable $f$, at the cost that $\psi_l$ is no longer orthogonal to $1, \zeta, \zeta^2$ under $d\zeta$ (handled below).

## Parallel order limit from the $J$-pole moments

By polynomial division, the parallel velocity integral for $\zeta^p e^{-\zeta^2}$ is

```math
F_p(\xi) = \frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty} \frac{\zeta^p e^{-\zeta^2}}{\zeta - \xi}\,d\zeta
= \xi^p Z(\xi) + \sum_{q=0}^{p-1} I_q \xi^{p-1-q},
```

where $I_q = \frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty} \zeta^q e^{-\zeta^2}\,d\zeta$ are the Gaussian moments. Substituting the $J$-pole rational approximation $Z_J(\xi) = \sum_{j=1}^{J} b_j / (\xi - c_j)$ and dividing $\xi^p / (\xi - c_j)$ splits $F_{p,J}(\xi)$ into a pure-pole part and a polynomial defect $D_p(\xi)$:

```math
\underbrace{\xi^p Z_J(\xi) + \sum_{q=0}^{p-1} I_q \xi^{p-1-q}}_{F_{p,J}(\xi)}
= \underbrace{\sum_{j=1}^{J} \frac{b_j c_j^p}{\xi - c_j}}_{R_{p,J}(\xi)}
+ \underbrace{\sum_{q=0}^{p-1} \left(I_q + \sum_{j=1}^{J} b_j c_j^q\right) \xi^{p-1-q}}_{D_p(\xi)} .
```

To linearize the dispersion relation into a matrix eigenvalue problem in $\omega$, `BOHH` keeps only the pure-pole part $R_{p,J}(\xi)$ and drops $D_p(\xi)$. Since $F_p(\xi) = O(\xi^{-1})$ has no polynomial part, $D_p(\xi)$ is the polynomial part of $\xi^p(Z_J(\xi) - Z(\xi))$, and the error is $R_{p,J} - F_p = \xi^p(Z_J - Z) - D_p$: even at finite $\xi$ where $Z_J \approx Z$, a nonzero $D_p$ directly enters the susceptibility.

In the $zz$ component ($v_\|^2 \partial_{v_\|} f$), an order-$l$ term $\zeta^l e^{-\zeta^2}$ reaches $p = l + 3$ ($+1$ from $\partial_\zeta e^{-\zeta^2}$, $+2$ from $v_\|^2$). Vanishing $D_p$ therefore requires the poles to reproduce all Gaussian moments $q < l + 3$:

```math
\sum_{j=1}^{J} b_j c_j^q = -I_q \quad (q = 0,\dots,M-1) \quad\Longrightarrow\quad l \le l_{\max} = M(J, T) - 3 .
```

Above $l_{\max}$, even roundoff-sized coefficients are amplified by $c_j^p$ and corrupt the eigenvalues. Both the tabulated pole precision and rounding in type $T$ bound $M$:

| $J$ | 4 | 6 | 8 | 10 | 12 | 16 | 20 | 24 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $M$ (`Float64`) | 3 | 5 | 6 | 8 | 12 | 14 | 20 | 24 | 28 | 19 |
| $l_{\max} = M - 3$ | 0 | 2 | 3 | 5 | 9 | 11 | 17 | 21 | 25 | 16 |

At $J = 32$, cancellation among large residues $b_j$ in the `Float64` pole table reduces $M$ below $J = 28$; in `Float32`, $M = 3$ at $J = 16$ and $M < 3$ for $J \ge 24$ (where even a Maxwellian loses its required 3 moments and `BOHH` warns).

## Moment-preserving parallel truncation

Because $\psi_l$ is not orthogonal to $1, \zeta, \zeta^2$ under $d\zeta$ ($\int \psi_{2n}\,d\zeta/\sqrt{\pi} \sim (\pi n)^{-1/4}$), simply dropping rows $l > l_{\max}$ shifts density (hence $\omega_p$ even at $k = 0$), drift, and parallel pressure.

When $N_\| > l_{\max}$, `BOHH` shifts the kept rows by the minimum-norm $\Delta c$ restoring those moments at every $v_\perp$:

```math
\min_{\Delta c} \lVert \Delta c \rVert_2^2 \qquad \text{s.t.} \qquad G_{\text{kept}}\,\Delta c = G_{\text{dropped}}\,c_{\text{dropped}},
```

where $G_{ql} = \frac{1}{\sqrt{\pi}}\int_{-\infty}^{\infty} h_q(\sqrt{2}\zeta)\,h_l(\sqrt{2}\zeta)\,e^{-\zeta^2}\,d\zeta$ for $q \in \{0,\dots,\min(2, l_{\max})\}$. Equal $L^2$ norms of $\{\psi_l\}$ make this the unique $L^2$-closest order-$l_{\max}$ series with the same density, drift, and parallel pressure.

- Only $q \le 2$ are constrained: matching all moments up to $l_{\max}$ is ill-conditioned ($\operatorname{cond} \sim 10^7$ at $l_{\max} = 16$) and excites spurious growth.
- At $J = 8$ ($l_{\max} = 3$), even parallel profiles retain only $l \in \{0, 2\}$, uniquely fixed by density and parallel pressure (collapsing a product VDF about $w_\| = v_{\text{th}\|}$ to a Maxwellian in $v_\|$). Resolving parallel kurtosis or suprathermal damping requires $J \ge 10$.

## Finding every root

The matrix has one state per pole $\xi_t = n\Omega + k_\| v_d + c_j k_\| w_\|$ and rank of its residue, each coupled only to the fields. Eliminating them leaves the $3\times3$ dispersion tensor, whose determinant has the same roots:

```math
D(\omega) = \omega I - \frac{k^2 I - \mathbf{k}\mathbf{k}^T}{\omega} - \sum_t \frac{L_t R_t}{\omega - \xi_t}, \qquad
p(\omega) = \omega^3 \det D(\omega) \prod_t (\omega - \xi_t).
```

`BOHH` solves for all $n$ zeros of the polynomial $p$ simultaneously by Ehrlich–Aberth iteration, Newton steps that divide out the other iterates so that no two reach the same root:

```math
z_i \leftarrow z_i - \Big[\frac{p'}{p}(z_i) - \sum_{j \ne i} \frac{1}{z_i - z_j}\Big]^{-1} .
```

This costs $O(n^2)$, against $O(n^3)$ for the dense eigenvalues. The set must reproduce $\sum_i 1/(s - z_i) = p'(s)/p(s)$ at one point $s$ per decade of frequency from $0.01\,\Omega_\text{ref}$ up, to a relative $\epsilon^{1/3}$ ($6\times10^{-6}$ in `Float64`), which exposes a missed or doubled root unless it nearly coincides with another. If it does not, `retcode` is `Saturated`. This is expected of kappa models at $J \gtrsim 28$, whose residues lose that many digits: the roots are usually still good, and a smaller $J$ or a `Double64` plasma confirms them. Elsewhere a root may be missing, and `eigvals(dispersion_matrix(plasma, k, alg))` is an independent check.
