### Changed

- `BOHH` finds its roots by Ehrlich–Aberth iteration instead of dense eigenvalues: several times faster, and accurate at large `J`, where eigenvalues of kappa models could be 10% off. Its `retcode` is `Saturated` if some roots may be missing; `nevals` counts determinant evaluations. See the [BOHH math notes](docs/src/bohh_math.md).
