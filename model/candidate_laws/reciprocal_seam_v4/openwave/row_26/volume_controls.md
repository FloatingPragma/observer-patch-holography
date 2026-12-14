# Can one history reading tell observers when volume is fixed?

**Each tested single rate fails.** This includes a reading sensitive to information invisible in every undisturbed exchange cost, and each of eleven separate delays with signed pulses. The comparison permits a smooth change of units, either increasing or decreasing.

[Rates and margins](volume_controls.json) · [Calculation](volume_controls.py) · [Independent pulse propagation](test_volume_controls.py) · [Required volume response](volume_direction.md)

## 2a · Measured contrasts

Use fresh copies of the simulated Level 4 path 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All outcomes count. For a proposed rate v, subtract the common reference. U and H denote [1% mixtures](nested_stress.md) toward uniform and the second harmonic. Y subtracts the negative hidden preparation from the positive one. Form X = H − .15 U.

| Single candidate | X | Y |
|---|---:|---:|
| Odd at 481–483, then odd at 290–481 after three visits, joint rate | +.00009391 | −.00007500 |
| Same colour at 481 after four visits | +.00058364 | −.00013125 |
| Signed pulse from 291 to 480 after 18 visits | −.00044708 | +.00024726 |

For the [signed comparison](boundary_signals.md) take the hit rate after +π/6 exposure less that after −π/6 on the same ray, using separate copies. Take .01 of the full second-harmonic contrast by linearity of the readout on a mixture. The [shorter signed comparison](cost_history.md) from 291 to 481 at count three has **Y exactly zero**. In its exact formula the four contributing joint sign rates are unchanged on Y. The calculation checks this on the integer two-colour direction before the common rotation average.

## 2b · The test that fails

Suppose one scalar controls both volumes to first order and the leading G2 relation holds on every admitted combination that keeps this scalar fixed. The [necessary derivative test](volume_direction.md) requires nonzero Y and X/Y > 1. Each row gives opposite signs. For a differentiable function of one rate the derivative at the reference multiplies all directions equally. A zero derivative fails the nonzero Y condition.

For a second check use [local preparations A and B](local_variations.md) with one or two recorded signs before the randomized waits. Measure each end-to-end signed comparison on these copies too, and form Z = A − .645 B from the reference-subtracted rates. The same regional hypothesis requires Z between 6.7 X and 9.5 X. **Every even stop from 4 through 24 fails separately.**

Allow 10⁻⁶ absolute error per raw hit rate, covering each signed contrast by 4.2 × 10⁻⁶ including rounding and the finite-wait uncertainty. Enlarge X and Z by 1.15 and 1.645 times that allowance. After propagating both signs of each error, the smallest distance from the required interval exceeds .0000023 at count 12. There X and Y also have opposite signs. This uses the calibrated modular uncertainties and the signed combinations of the previous test. A constructed response W−kM passes that check by design.

These exclusions concern individual readings with fixed settings. Combinations of histories can retain more information. Neither a geometric volume measurement nor a determination of gravitational stress follows from these controls.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.volume_controls"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_volume_controls"
~~~
