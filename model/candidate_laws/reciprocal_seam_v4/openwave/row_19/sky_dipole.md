# One radius separates sources that have the same sky power

**Keeping the direction of each comparison resolves a factor of two in enclosed source energy.** In the same calculation the first angular moment changes four times as much at half the radius. This is a measured source statistic in a supplied angular arrangement. The free motion that would establish gravity remains a separate prediction to prove.

[Recorded probabilities](sky_dipole.json) · [Experiment](sky_dipole.py) · [Independent integration](test_sky_dipole.py) · [Finite implication](SkyDipole.lean) · [Single epoch with a guard](guard_dipole.md) · [Fixed centres and the entropy comparison](fixed_dipole.md) · [Pair interaction test](../row_26/pair_rim.md)

## 2a · A sky comparison without source labels

Retain the [two hidden profiles](sky_source.md), four equally likely copies with assigned radii A = (0,0,1/2,1/2) or B = (0,1/4,1/4,1/4). Each contributes the same compact signed pulse. Give the source displacement an isotropic direction and draw an independent uniform sky direction. Its cosines to the survey axis and displacement are x and y. These are independent uniform on [−1,1] for a noncentral shell. With R the selected shell and w the survey radius, read the nearest stop to
\[
 s=m(1-wx+Ry),\qquad s_i=1/8+i/N,\quad N=960 .
\]
The apparatus uses the placement to select the stop. The receiver never scores R, y, the side of a shell or an assumed force. The directions, placements, additive mixture and common conversion to labels are supplied. The two epochs \(m=1/2\pm8/N\) refer to two sets of comparisons. No global clock or moving survey station is assumed.

On prepared E,D paths, collect [the two signs](../row_26/sky_clock.md) from independent pairs with a common hidden preparation sign at that stop. Use the original continuing records, including waits, two per sweep. These are expectations in simulated follow-ups. On each trial with product b of the two reported signs, score a yes with probability \((1+x s_i b)/2\). The scalar control drops x. All attempts count. With yes rate d and independently measured blank rate c form
\[
 L(m)=4m^2N^2(2d-1)/c^2 .
\]
Each pulse has the same c within a trial family. Different normalizations require calibration before combining the reports. In a separate comparison the [E team at stop 360](../row_26/single_stop.md) predicts the first two source clock moments E and P without seeing these sky readings.

| Survey w | A slope | B slope | Total E inferred inside A | Inside B |
|---|---:|---:|---:|---:|
| 1/16 | 1767.96074 | 883.98037 | 27.62439 | 13.81219 |
| 1/8 | 441.99019 | 220.99509 | 27.62439 | 13.81219 |
| 3/16 | 196.44008 | 98.22004 | 27.62439 | 13.81219 |

At 1/8 the first scalar rates coincide at .5000145350. The directed rates are .4999984080 and .4999992040. At fixed \(c>.87\), an error of \(10^{-8}\) in each directed rate costs less than .183 in the enclosed estimate at that radius. This follows by summing the two absolute slope coefficients and multiplying by \(4w^2\). Include blank, geometry and clock errors separately. No counting precision is claimed.

## 2b · Why exterior sources cancel

Require every nonzero bin, including its edges, to satisfy \(|1-s/m|<|R-w|\). In the tests even the six-sweep translation fits. At \(R>w\) the y interval of every such bin fits at every x, so the conditional mean of x is zero. At \(R<w\) its x interval fits at every y, so the bin has probability \(1/(2Nmw)\) and mean x of \((m-s_i)/(mw)\). This includes a central source. Neither result uses a field equation.

The [sign comparison](../row_26/mark_limit.md) gives \(\mathbb E[b\mid i]=\pi c^2h_i^2/(2N^2)\). Hence each interior copy contributes
\[
 L(m)=(mE-P)/w^2,\qquad (E,P)=(\pi/N)\sum_i(s_i,s_i^2)h_i^2
\]
before averaging over copies. Exterior copies contribute zero. For four copies the slope times \(4w^2\) gives the total enclosed E and the negative intercept times \(4w^2\) gives the enclosed P. [Lean](SkyDipole.lean) checks the weighted sum, cancellation, two-mark inversion and radius doubling given these angular bin identities. The [test](test_sky_dipole.py) integrates in the opposite order and compares the result with the separate pulse measurement. Two epochs remove the unknown intercept in this linear comparison. A [different directional weight](guard_dipole.md) needs only one with additional support information.

Moving a centred source to R=1/16 inside w=1/8 preserves its answer. Shifting the pulse six sweeps later increases the slope by 81/80 while omitting the clock weight misses this change. Aligning the exterior shell at R=1/4 with the outward axis gives the **opposite** of the centred signal at w=1/8. A touching shell also fails the interior formula. Angular calibration, incoherent mixing and the empty band matter.

**Scope for OW-19 and OW-26.** The dipole supplies an enclosed source in the stated menu. Even where the scalar sky average was identical, the [proposed quadrature law](../../../reciprocal_seam/openwave/row_19/GRAVITY_CHAIN.md#why-an-outer-star-can-keep-its-speed) would distinguish the two profiles by a factor of \(\sqrt2\) in excess attraction if E represented ordinary mass. The comparison establishes neither the square-root law nor its coefficient. The [timed light test](../row_26/one_path.md) still requires a proper volume and a shared physical propagation response on this source. The power law of the dipole alone establishes no fall, light deflection or galactic profile.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_19.sky_dipole` from the repository root.
