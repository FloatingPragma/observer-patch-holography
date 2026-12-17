# Predicting normal motion at one mark

**2a · Measurements and fields.** On matched copies L and R compare four groups of charged colour–vacancy releases. Each team can use one local mark. A difference of sixteen fourth powers keeps the response from all four groups together. The same difference of squares always vanishes. In a periodic grid calculation the two readers predict the 96 later real fourth differences to \(2.78\,10^{-10}\) after calibration at those marks.

**2b · Shared motion.** Twelve hidden programmes include opposite initial velocities, opposite offsets and both together. The one-mark predictions pass 192 separately simulated directional count comparisons. The unlocated counts independently recover the effective release fractions. If both sets of controls use twelfths, agreement on those fractions is forced within the errors. Matching the programmes also requires the prescribed regular continuation and mode family.

[Proposition N.151](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=357) · [Finite and limiting reports](wick_track_source.json) · [Reader](wick_track.py) · [Results](wick_track.json) · [Tests](wick_track_test.py) · [Algebra](WickTrack.lean)

## What is measured together

Use the [split release](wick_release.md), with one active colour of charge +1, a vacancy and the same static balancing gradient in each slot. There is one visit per enabled pair. An off switch leaves the pair parked. Four disjoint slots admit sixteen treatments. On each treatment measure a Wick square or fourth on a fresh terminal copy. The signed sum uses \(+1\) for an even number of enabled pairs and \(-1\) otherwise. Finally halve the difference on reversing the colour placement of slot four. Neither the charge path nor its residence is monitored.

Through the last activation the early slot is too distant to affect any later active electric reading. On the common input the observed leg with enabled slots \(S\) is therefore
\[
 X_S=Y+\sum_{j\in S}D_j.
\]
Here \(Y\) is the parked reference and the \(D_j\) are the full terminal responses including detuning and integrated residence. The sign sum removes every word missing a slot because the omitted switch contributes equal and opposite weights. The square and vacuum subtractions drop out. The fourth leaves the 24 ordered products of distinct responses, with all input correlations retained. This argument needs no hypothesis of commuting \(Y,D_j\). In the stated calibration the different \(D_j\) commute with each other. The [Lean file](WickTrack.lean) checks the commuting finite polynomial identities, panel inversion, fourth polynomial and count normalization.

Let \(P,Q\) be the two oriented fourth responses when slot four uses a pure late or early programme. Prepare fractions \(-t,s\) of those alternatives for the first panel, and \(s,t\) for its companion. A negative coefficient reverses the fourth placement. Unused fractions keep the fourth parked. Fractions are allocations of preparations across signed patches, with \(|s|+|t|\le1\). Use both placement contrasts in each. At any one mark the two real panel readings obey
\[
 z=sQ-tP,\qquad w=sP+tQ,\qquad s+it=\frac{z+iw}{Q+iP}.
\]
No fourth baseline, exact single-charge transfer probability, absolute gain or common time origin between teams appears here. The word “one” counts a local mark, not a single shot. Two panels are needed to identify two arbitrary real components in this linear class at one mark. An unresolved reference leaves the ratio undetermined.

## Why the same fractions predict a trajectory

Use the [timed programme](seam_drive.md) implemented by charged releases as in [the regular limit](wick_release.md). Take the fixed pulse width as unit. Let \(D=U-iV=((1+i\tau)^2+|r_\parallel|^2)^{-1/2}\) on the plane. The real profiles are the cosine and sine legs with the corresponding constant rescaling. The fourth slot now supplies
\[
 Z=sV-tU,\qquad W=sU+tV.
\]
Each of the first three slots supplies either \(U\) or \(V\). In the resolved limit the signed difference divided by 24 and the fourth Wick normalization gives the product of the four means. The limit follows for each of the finitely many subsets by the charged release argument. To make the placement common, minimize later exposure to the union of earlier slots, still order \(a^{-1/2}\) contacts at spacing \(a\). Use disjoint physical placements and the prescribed two delays. The sign weights are implemented by numbers of patches of each sign in the fixed detector. They are not fitted to the counts.

For \(a_0=\sqrt{2/3}\) use a fixed pure square prepared by the two-amplitude subtraction of the timed programme. The two surface means are
\[
 4a_0(U^2-V^2),\qquad
 8a_0[Z(U^3-3UV^2)+W(3U^2V-V^3)]
 =8a_0\operatorname{Re}[(is-t)D^4].
\]
The square is identical for all preparations. The [counter comparison](seam_count.md) then has \(a=a_0,\ b_x=b_y=0,\ b_z=a_0(s+it)/\sqrt2\). The normal centre at age \(\tau\) is \(x_z+\tau v_z\) with
\[
 v_z-i x_z=\frac{\sqrt2\,\bar a b_z}{|a|^2+2|b_z|^2}
 =\frac{s+it}{1+s^2+t^2}
 =\frac{(z+iw)(Q-iP)}{P^2+Q^2+z^2+w^2}.
\]
In particular a positive or negative pure \(s\) programme at full strength gives \(v_z=\pm1/2\) at the same initial location. The position concerns the conditional centre of single detections in the limiting field. It says nothing about an individual stock path.

## Can the other side check the fractions?

Yes in this family. Each team keeps the no-count and single unlocated bins as well as single positive, single negative and remaining outcomes. Let \(\eta=|a|^2+|b_z|^2\). The same two-mode counter gives
\[
 p_{\rm u}=e^{-\eta}|a|^2/2,\qquad p_++p_-=(1+s^2+t^2)p_{\rm u},
 \qquad
 \frac{p_+-p_-}{p_{\rm u}}=\frac2\pi(Rs-It)
\]
on the normal axis. Here \(I,R\) are the measured-age functions of [the counter](seam_count.md). The last equation follows by multiplying the earlier contrast by \(1+s^2+t^2\). It survives any common nonzero coherent amplitude. At the prescribed amplitude the no-count probability divided by three gives a second denominator. At ages zero and one the two rows are independent. Counts alone therefore recover the signed control fractions before consulting the finite fit.

The largest component discrepancy is \(9.62\,10^{-6}\) or less using single unlocated counts and \(7.98\,10^{-6}\) or less using the no-count bin. At combined tolerances below .000233, the two descriptions must use the same twelfths. The reader checks every report is consistent with its inferred grid point. Without quantized schedules the comparisons give error intervals. Without the two-mode restriction other spectra may give the same readings.

## What was computed

The [input reference](wick_release_signs.json) traces the split action to release `20261203-electric-seams-v1`, Level 202 `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Its receipt digest is checked. None of the new preparations is an archived occurrence.

**Finite calibration.** The Collider generator uses 192 sites per side and physical side \(4\pi/\sqrt3\). The three late dual bonds start at \((0,-8),(0,0),(0,8)\). The fourth starts at \((0,16)\) late or \((64,64)\) earlier by 102 complete-mode marks. Every bond points along the first axis. The shortest early-to-late distance in the triangular graph is at least 120, exceeding the available range even allowing endpoints. Put the same centred c5 fluctuations on all contacts. On the same Fourier leg as the earlier release, use the imaginary part of \(Q_{1,0}\) rotated by \(\pi/192-\pi/6\), dividing by unit dipole gain \(K=.023594743774\). The two last-slot spatial projections have opposite signs. The age difference is near a quarter cycle of this mode. The reader needs no assumption of an exact quarter cycle.

For each subset the generator evaluates full terminal Wick expectations by integrating the return and crossing dwell amplitudes of the earlier charge calculation. To reproduce it, let \(c_k(u)\) be those amplitudes for final word \(k\), including electric phases. At each slot, for incoming correlated \(F\), use the exponential-series coefficients through order four of
\[
 \sum_k\int\!\!\int
 \bar c_k(x)c_k(y)e^{-2i\chi s_e F(y-x)}
 \exp[\lambda s_e(kJ+q y+\bar q x)/K]\,dx\,dy .
\]
Here \(s_e\) is the link orientation, \(q=-2i\chi\langle YF\rangle\) for the unscaled free test, and \(J\) is its direct terminal translation plus every later parked price displacement. The constant return atom is included. The kernel follows by contracting the first-factor phase with the linear field test on both sides. Internal Wick contractions are removed. The input readings commute through activation, so multiply the four series, average with their joint Gaussian, and multiply coefficient \(j\) by \(j!\). The [independent check](wick_track_test.py) evaluates just the surviving responses via the two-level transfer and integrated residence matrices, eight Gaussian points per slot instead of five. It agrees with the direct sixteen-treatment integration to \(3\,10^{-10}\). These finite data are numerical expectations rounded to ten places. There is no claim of archival or laboratory measurement at that precision.

| Team | First mark | Reference norm | Reserved marks | Largest reserved field discrepancy | Largest count discrepancy |
| --- | ---: | ---: | --- | ---: | ---: |
| L | 16 | 1.36943 | 58, 97 | 2.36e−10 | 5.27e−6 |
| R | 29 | 1.10273 | 71, 162 | 2.78e−10 | 7.05e−6 |

The two readers infer from their first panels separately. At each reserved mark the pure reference is measured again before predicting both unknown panels. The largest square difference is below \(2.51\,10^{-10}\). Repeating the first response for its companion fails eleven programmes per team. The [raw file](wick_track_source.json) contains no signed fractions. The schedule generator holds the preparation key outside the reader.

**Limiting detector.** The generator applies the actual fourth polynomial to planar quadratures over a cycle. The second and fourth Fourier coefficients give the mode input to the earlier spatial quadrature and count simulator. No position or velocity enters this calculation. L and R use their [clock comparisons](seam_ranges.md), with axes along the normal or an oblique axis of normal projection \(2/3\), at ages 0, 1, 3 and 5. All 192 contrasts are withheld from the forward inference. The separate inverse check uses the first two normal settings. Reflected normal motion fails eleven preparations per team. Zero velocity fails nine and zero offset fails eight. These are simulated counts in the regular limit, not counts in a 192-site box. The finite contact calibrates the controls, and the inverse tests their correspondence. A theorem identifying an arbitrary finite patch with the limiting pulse is not assumed.

**Error budget.** An allowed error \(\epsilon=2\,10^{-7}\) on each finite mean gives complex panel uncertainty \(16\sqrt2\epsilon\). Since \(|s+it|\le1\), division costs at most \(32\sqrt2\epsilon/|Q+iP|\) using the measured norm. The derivative norm of \(\alpha/(1+|\alpha|^2)\) is at most one. The resulting motion errors are below \(8.21\,10^{-6}\). This allowance tests sensitivity to input errors. The integrations are checked numerically, without interval certification.

There are \(2^{40}\) simulated trials per count setting with allowance \(4\,10^{-6}\) per bin. The total Hoeffding bound is below \(1.01\,10^{-12}\) for ideal independent trials. Modulo-sixteen aliasing costs at most \(1/16!\) since \(\eta\le1\). For bin error \(e\), the contrast costs \(2e/.17\) using the observed minimum located fraction. In the inverse comparison the unlocated bin costs \(4e/.12\) and no-count normalization costs \(8e/.36\), since the normalized difference is at most two. Add clock costs .000011 for the usual contrast and .000022 for the inverse before applying the absolute inverse rows. The count generator and the field reader use distinct integrations. Permuting the count panels, reversing the count sides or reversing the held companion all trigger the tests.

## Replay

From the research repository run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/wick_track_source.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.wick_track
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/wick_track_test.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/WickTrack.lean")
```

The two copies of `wick_track_source.json` have SHA-256 `99fb03bfec566b49636df0abf53170b16daff535d20b79f0b5cf76b509ccc818`.
