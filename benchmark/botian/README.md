# PlasmaBO vs BO-T

[BO-T](https://github.com/FusionAlpha/botian) is the Python reference of Tian, Xie & Wei (2026);
`BOHH` uses the same reduction to the pole states the fields couple to. Here both solve the same
truncated relation from BO-T's own inputs at the same wavevectors.

> [!TIP]
> **Same roots, 16–50× faster per wavevector; ~350× on a threaded (k, θ) map; ~390× when following
> the instability branch.**

![benchmark](https://github.com/JuliaSpacePhysics/PlasmaBO.jl/releases/download/benchmarks/botian-904f8d28.png)

| task | PlasmaBO solver | BO-T | PlasmaBO | speedup | PlasmaBO root vs BO-T |
|---|---|---|---|---|---|
| ring-beam ([Umeda+ 2012](../../docs/src/ringbeam_Umeda12.md)), all roots, 117 k | `BOHH(8, 8)` | 27.9 s | 0.6 s | **50×** | ≤ 1e-06 |
| firehose ([Astfalk+ 2017](../../docs/src/firehose_Astfalk17.md)), all roots, 46 k | `BOHH(2, 24)` | 5.3 s | 0.3 s | **16.5×** | ≤ 1e-04 |
| ring-beam (k, θ) map, all roots, 510 k | `BOHH(8, 8)`, 10 threads | 147 s | 0.4 s | **352×** | |
| ring-beam (k, θ) map, unstable branch | `Continuation(BOHH(8, 8))` | 147 s | 0.38 s | **387×** | max γ/Ωe 0.788413 vs 0.788413 |

<sub>Apple M5, Julia 1.14, PlasmaBO at `904f8d28`, Python 3.12 + NumPy/SciPy on Accelerate, BO-T at `b9acc6d`.</sub>

## Reading the results

- **Roots.** Every PlasmaBO root in BO-T's plot window is also a BO-T root, to `|Δω|/(Ωe + |ω|)` in
  the last column. BO-T returns more roots: it also keeps pole states whose field coupling is below
  roundoff, while `BOHH` drops them.
- **Speed.** Per wavevector, `BOHH` finds all roots by O(n²) Ehrlich–Aberth iteration on the reduced
  dispersion determinant instead of an O(n³) dense eigensolve (16–50× faster). Threading sweeps pushes
  the 2-D `(k, θ)` map to ~350×, and `Continuation` follows one root by damped Newton steps without
  solving the full spectrum.
- **Timing scope.** BO-T's timings cover its eigensolve only. Its root selector adds ~1.3 s per wavevector on the ring-beam case.

## Accuracy outside the benchmark cases

Both benchmarks above stay in the safe window where the J-pole approximation supports every parallel Hermite order (`N∥ = 0` for [ring-beam](../../docs/src/ringbeam_Umeda12.md); `N∥ = 16, J = 24` for [firehose](../../docs/src/firehose_Astfalk17.md), where `J = 24` supports up to order 21). Two solver choices in `BOHH` matter outside that window:

- **Too few poles (`J = 8`):** the J-pole moments only support parallel orders up to 3. Keeping all 16 orders loses the mode entirely; `BOHH` truncates while preserving density, drift, and parallel pressure, recovering the branch (with ~14% extra damping where the dropped orders would resolve the kappa tails). Raising to `J = 20` (supports up to order 17) recovers the exact branch in both formulations.
- **Large pole residues (`J = 28`):** all 16 orders are kept, so the Hermite dispersion relation is identical. On the same matrix, dense `eigvals` scatters from residue cancellation, while Ehrlich–Aberth stays on the exact curve.

Each panel below changes one numerical choice inside PlasmaBO on a damped ion mode in a solar-wind product bi-kappa plasma (`κ∥ = 8, κ⊥ = 40`, `N = 3`, `N∥ = N⊥ = 16`, `θ = 30°`), using `BOPBK` on the original distribution as an independent physical reference. See [the BOHH derivation](../../docs/src/bohh_math.md) for the moment limits, truncation, and completeness checks.

![accuracy](https://github.com/JuliaSpacePhysics/PlasmaBO.jl/releases/download/benchmarks/botian-accuracy-904f8d28.png)

At the central wavevector `k d_p = 2.04` (`ω/Ωp`; exact `BOPBK`: `0.65285 - 0.18987i`):

| J | role | unrestricted / dense | PlasmaBO | rel. error vs `BOPBK` |
|---:|---|---:|---:|---|
| 8 | parallel truncation (orders ≤ 3 supported) | branch lost (`0/21`) | `0.64757 - 0.21712i` | `4.1%` (damping ~14% strong) |
| 20 | control (all 16 orders supported) | `0.65287 - 0.18983i` | `0.65287 - 0.18983i` | `6.1e-5` vs `6.3e-5` |
| 28 | large-J residues (all 16 orders kept) | `0.61833 - 0.20285i` (`17/21`) | `0.65288 - 0.18983i` (`21/21`) | `5.4%` → `7.4e-5` |

## Reproduce

```sh
git clone https://github.com/FusionAlpha/botian /tmp/botian && uv venv /tmp/botian/.venv
VIRTUAL_ENV=/tmp/botian/.venv uv pip install -r /tmp/botian/requirements.txt -e /tmp/botian
/tmp/botian/.venv/bin/python botian.py /tmp/botian      # BO-T roots + timings → results/, ~3 min
julia -t auto --project=../../docs compare.jl           # speed table and benchmark.png
julia --project=../../docs accuracy.jl                  # accuracy table and accuracy.png
```
