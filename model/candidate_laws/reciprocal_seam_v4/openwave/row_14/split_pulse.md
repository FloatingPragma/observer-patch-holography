# Can two separated fragments give all three positive pulse responses?

**Yes. A single sharp split gives all three signs of P left.** The absolute rate at count 64 still separates these preparations. Even allowing arbitrary coherence among the sixteen splits supplied at count 40, their largest computed rate is .087616 rounded up. The smallest among the three original P launches and their coherent combinations is above .098599.

[Predictions](split_pulse.json) · [All sixteen columns](split_pulse.py) · [Short replay](test_split_pulse.py) · [Pulse and event scores](relative_pulse.md)

## Same impulse, different preparations

Use the twelve holders from 1557806156 to 1557806862 on the Level 202 path, radius 7,904. Release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring. These are simulated follow-ups with live ends, parked faces, zero exterior and four matched continuing counts per sweep including waits.

At count 40 supply two neutral [minimum-price fragments](../row_13/escape.md#the-price-that-the-observers-can-certify) with both central holders vacant and an alternating colour triple on each side. Allow any coherent input in this sixteen-dimensional space, including the corresponding electric writes. After twelve counts use the [same central impulse](relative_pulse.md#what-the-receivers-do) for count 53 alone. On fresh copies ask whether positions 10 and 11 report one lower and one vacancy. Include all misses. Use the unfiltered pass, with no colour selection. At 64 also read the squared-radius difference R and broad pair excess B on passes, scoring zero on misses. Each Δ subtracts the minus-pulse mean from the plus-pulse mean.

| Supplied input | Pass at 64 | ΔR at 64 | ΔB at 64 | Δpass at 66 |
| --- | ---: | ---: | ---: | ---: |
| P left at 0 | .148582 | +.002609 | +.000381 | +.000133 |
| Split 0 at 40 | .065403 | −.001044 | −.000172 | −.000104 |
| Split 10 at 40 | .080736 | +.000905 | +.000075 | +.000039 |

Number the splits from zero in the receipt. Split 0 is `CCLCU0 0CCLCU`. Split 10 is `UCCLC0 0UCCLC`, with C for colour, L for lower and U for upper. Split 10 was selected after screening the sixteen sharp layouts. Coherence also matters. Splits 8 and 9 each give negative Δpass at 66. Their normalized sum gives +.00002031 and their difference gives −.00016764. A record distinguishing 8 from 9 returns their classical average for either sign.

## What a single pass question can distinguish

The [two-age check](last_pair.md) certifies a gap with integer arithmetic on the measured probability banks. It also covers the same sixteen splits at count zero.

The [reach argument](relative_pulse.md#why-the-sign-is-invisible-first) fixes the pass rate through 65 for all pulse signs. The script applies exp(−isF/54) directly at count 52 for pulse s and central cut reading F. It propagates four input columns at a time. For each terminal score W, collect the passing amplitudes Mₛ across batches, preserving relative phases. The per-attempt mean on normalized input x is x† Mₛ† W Mₛ x. Subtract the two matrices before taking the extreme eigenvalues for a contrast.

| Reading | Numerical range over all coherent splits at 40 |
| --- | ---: |
| Pass at 64, either sign | .0412568 to .0876158 |
| Pass at 66, minus | .0353631 to .0868951 |
| Pass at 66, plus | .0352672 to .0869744 |
| ΔR at 64 | −.0036970 to +.0031284 |
| ΔB at 64 | −.0006590 to +.0003929 |
| Δpass at 66 | −.0004626 to +.0002607 |

These are individual ranges. The [unfiltered P bank](relative_profile.json) at 64 gives a minimum of .09859916 without the impulse, which transfers by the same reach argument. Convex mixtures obey the same extrema. This compares rates across trials. It cannot identify a launch on one pass or exclude arbitrary prior breakup and reassembly. The comparison uses a specified supply time and a restricted fragment space. The original P preparations evolve for longer.

For the three signs on split 10 an absolute error of 10⁻⁶ per directly averaged score or probability costs at most .000002 on its difference. The eigenvalue ranges are numerical predictions. They do not enclose propagation or calibration error. The short tests repeat the four sharp controls, both coherent combinations and the original split comparison. Run the full calculation to reproduce the ranges.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.split_pulse"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_pulse"
~~~
