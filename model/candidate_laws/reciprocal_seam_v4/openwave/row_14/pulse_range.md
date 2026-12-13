# Which pulse sign survives a change of launch?

**The first response at the last two holders keeps its sign on every P launch.** At count 66 a positive central circulation raises the probability of a lower and a vacancy there by more than 32 per million attempts compared with a negative circulation. The two tested split preparations give the opposite sign. Both earlier internal responses reverse within P itself.

[Readings](pulse_range.json) · [Calculation](pulse_range.py) · [Exact bounds](test_pulse_range.py) · [Impulse and controls](relative_pulse.md)

Use the same twelve holders from 1557806156 to 1557806862, Level 202, radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Replace P left by any coherent combination or mixture of the three [signed P launches](../row_13/escape.md#one-launch-and-one-release). Compare identical launch distributions for both settings. Keep the central electric reading F unresolved at count 52. On count 53 insert s = ±1 on cut 5 with the same closed return. The calculation applies the relative phase from [(F+s)²−F²]/108 directly. Restore the circulation before count 54. Read the same terminal pair and charge scores, counting every miss as zero. No launch classifier is used.

| Response at +1 less response at −1, per million attempts | Minimum | Maximum |
|---|---:|---:|
| Squared-radius gap R at 64, link² | −787.24 | +3724.03 |
| Broad excess B at 64 | −123.70 | +591.65 |
| Last-pair pass at 64 | 0 | 0 |
| Last-pair pass at 66 | +32.37 | +216.87 |

The first P basis input gives −743.904 and −113.3484 in the first two rows. The second gives +1690.4043 and +191.2825. A fixed pass probability through count 65 therefore does not fix the direction of the internal change. At 66 the comparison reaches the last pair for the first time. The [two neutral fragments](relative_pulse.md) supplied at count 0 or 40 give −14.46 and −103.73 per million respectively. This distinguishes ensemble responses on those preparations. A single pass cannot identify the input. A [third split](split_pulse.md) reproduces all three positive signs. The [absolute pass probability](last_pair.md) distinguishes the specified families without identifying a binding energy.

For each sign use three basis launches and equal pairs with relative phase 1 or i in order AB, AC, BC. Subtract the mean of the corresponding diagonals from the real-pair reading for the real part of the off-diagonal. Reverse this subtraction on the i pair for its imaginary part. The resulting Hermitian difference gives the entire range by the Rayleigh principle. The tests use integer leading minors on the rounded banks and bracket each nonzero extremum within one unit of 10⁻¹⁰ by moving its bound inward until the determinant is negative. The exact zero follows from [causal reach](relative_pulse.md#why-the-sign-is-invisible-first).

If each raw mean costs at most ε, the difference costs 2ε on each diagonal and 4ε on each real or imaginary off-diagonal component. The operator error is at most (2 + 8√2)ε. Thus ε = 10⁻⁶ retains the uniform positive sign at count 66 and the opposite signs of both direct split contrasts. This is a resolution requirement on directly averaged scores. No propagation enclosure or achieved experimental precision is assumed.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.pulse_range" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pulse_range"
~~~

Omit `--mounted` to replay the deposited wiring alone.
