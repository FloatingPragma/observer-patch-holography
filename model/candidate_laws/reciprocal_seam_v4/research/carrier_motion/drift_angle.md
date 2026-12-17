# Ranging between two moving pairs without turning an aperture

**2b · Shared geometry.** The two homes recover all 45 squared ranges from ten sums of squared pulse delays. Each setting compares disjoint sightings from one interval of the [four-mark release](BIRTH.md#clocks-and-motion-at-the-two-ends). Matching upper to upper and lower to lower uses the observed order at each stop. Even choosing the shorter of the two possible matchings as the range fails on 43 comparisons. The angular correction predicts the separate held field readings.

[Analysis](drift_angle.py) · [Receipt](drift_angle.json) · [Tests](test_drift_angle.py) · [Lean algebra](DriftAngle.lean)

## What is given to whom?

* The [opening](opening.json) is from `20261203-electric-seams-v1`, Level 202, radius 3,000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The follow-up takes the strict BC birth with both collars, the three neighbouring colours and the repeated visits of [BIRTH](BIRTH.md). No displacement is booked. The continuation and the pulses are calculations on fresh copies.
* Home 1597171498 reads the stocks. Home 1597171516 reads the electric differences. They match ordered upper and lower locations at local records 74, 25, 98 and 31 in [the marked trial](birth_paths_signs.json). These labels name events. They do not measure the optical delays. The last interval alone contains at least 7,378,536,717 occurrences of each chosen transition among \(2^{48}\) trials. The analysis compares full transition counts at both ends.
* Use the same fixed single-holder apertures as the [ordered comparison](birth_surface_signs.json). The calibrated planar responses, matched launches and local delay unit of the two-tail scalar construction are supplied. The pilot vectors in [the deposit](free_pair.json) set the planar apparatus only. Their cumulative sums divided by two give the individual aperture translations. No angle, centre, depth or pair distance enters the pulse code. The receiver of the ten sums needs only the holder names and the common calibration. The pulses are retests at the two reported settings on copies, without changing the motions whose marks select them.

## One sum per setting

For a single squared aperture distance \(a\) the cumulative response through bin \(i\) is \(g\sqrt{((i/n)^2-a)_+}\). Set \(n=2^{20}\), assume gain at least one and retain the first reading above \(\tau=.001\). Allow a deterministic error \(\eta=10^{-5}\) per comparison. On the displayed pilots the code computes the first bin with rational arithmetic and integer square roots using several gains between one and two. Each receiver can instead find this trigger by testing cumulative windows. The inference uses only the sum \(N=i^2+j^2\) of the two trigger indices squared. The local ticks are measured from matched launches with known leads. For two legs the first positive readings and the preceding upper bounds imply

\[
 (N-2\sqrt{2N}+2)/n^2 - 2(\tau+\eta)^2
 \le P=a+b \le N/n^2 .
\]

Here \(i+j\le\sqrt{2N}\). This is the intercept of the joint circular gate. The proof assumes the stated calibration and resolution. No optical electronics at this resolution are inferred from the archived birth.

Write \(d_{ij}\) for the unknown single-holder squared distance. For the ordered transition \(ij\to kl\), \(P=d_{ik}+d_{jl}\).

| Measured transitions in order | Information recovered |
| --- | --- |
| AB→CE, AB→DE, AC→DE, BC→DE, AB→CD | Successive sums around AC, BE, AD, CE, BD, AC |
| AC→BE, AC→BD, AD→BE, BD→CE | AB, CD, DE, BC by subtraction |
| AB→EC | AE by subtracting BC |

Alternating the first five sums yields twice AC. Cyclic permutations recover all five. The ten by ten incidence matrix has determinant of absolute value two. Ten sums are minimal for ten unrestricted scalar leg values by rank. Euclidean restrictions or separated arm timings may permit fewer. Both CE and EC are recorded, with no forced relabelling or rotated probe.

For any two sightings write \(C=d_{il}+d_{jk}\) and \(L=\sqrt{d_{ij}d_{kl}}\). If the two pairs are \(m\pm u,n\pm v\), then \(P/2=|m-n|^2+|u-v|^2\) and \(C/2=|m-n|^2+|u+v|^2\). Thus

\[
 \cos\theta=(C-P)/(2L),\qquad
 D=(P+C-2L)/4=|m-n|^2+(|u|-|v|)^2 .
\]

The same-side convention for both half-separations is the one used by the material ruler. Neither an absolute normal sign nor the handedness of the planar axes follows from these sums. With planar apertures this construction has at most three dimensions. The ten-sum inversion itself needs no planarity assumption. On the recorded BC→AD→AC→AE branch, ignoring order, polarization of the six squares gives six times the tetrahedral volume in \([.144744292,.145699886]\). This branch accounts for 425,233,482,868 trials. Its first step is outside the ten settings. The square is in \([.644413787,.644471740]\), against about one from the shorter matching. The largest radius of any reconstructed square is below .0000313.

## 2a · Independent checks and the field comparison

**Unturned readings.** Use only the first nine transitions above in the unturned [ordered surface records](birth_surface_signs.json). For \(S_t=(3+it)^2\), the two planar transforms give \(F_t=9/\sqrt{(S_t+a)(S_t+b)}\) using the two continued roots. Hence \(Z=((F_0/F_2)^2-1)/(-4+12i)=(S_2+9+P)/((9+a)(9+b))\). The ratio gives \(P=12\Re Z/\Im Z-14\). At \(10^{-10}\) absolute allowance per real component, propagated with rational intervals, the BCD Gram determinant exceeds .79999. With B as origin project A and E onto that triangle by its inverse Gram matrix. Twice the product of their residual heights bounds the missing contribution to \(d_{AE}\), in any Euclidean dimension. The resulting interval \([8.406832053,8.406944707]\) agrees with the tenth pulse. Mistaking AB→EC for AB→CE gives less than 5.513. The [reflection test](test_drift_angle.py) gives an example where nine sums leave 11 and 35 possible for the same leg. Direct evaluation on the independently displayed single-holder pilots agrees with these nine raw inputs at all three lags within \(5.09\,10^{-12}\). Shared registration and the scalar law enter both checks.

**Withheld readings.** For the causal inversion only, compare the 45 squares with the independently read colour ruler. The largest discrepancy is below \(1.61\,10^{-6}\). The 135 held turned responses at lags 0, 2, 4 differ from \(9/(S_t+D)\) by less than \(9.16\,10^{-8}\). The derivative in \(D\) has magnitude at most \(1/9\) at these lags. On the separate single-stop copies each home uses the [blind colour frequencies](birth_colour_signs.json) at 19 delays and the [clock comparison](birth_beat_signs.json). Applying the weight bounds of [the two-home inversion](birth_track.py) with the new kernel gives 80 later returns per home. If \(M\) is the measured inverse without its normalization column and \(K\) the predicted array at lag 4, the absolute allowance is
\(2(8\,10^{-8})\|K^\top M\|_\infty+\delta D/9+10^{-10}\).
It is below \(6.50\,10^{-6}\). The largest discrepancy is below \(1.08\,10^{-7}\). Replacing the corrected kernel by the unturned product fails 79 comparisons at each home. These conditional bounds inherit the calibration and numerical allowances of the supplied responses. The unmarked evolution between release and a single stop differs from measuring all four marks.

**Which side?** A relative reflection changes the predicted squared range to \(D+L\). All 45 held simultaneous turned readings exceed the corresponding opposite-side prediction \(9/(9+D+L)\) by more than .03681 after the interval allowances. This tests the common sign for this registered detector up to overall reflection. The ten sums alone leave each such sign free.

**Circular gates.** As a separate check of the nine-ratio route, integrate planar pulse means over bins of width \(h=1/4096\). For every assignment test three gates at offsets \(-1/4,1/4,1\) from the intercept rounded to sixteenths. Rounding both times up costs at most \(2h\sqrt{2s}+2h^2\) at gate \(s\). All 270 calculated values agree within .00139, with allowances below .00284. At 28 direct settings the uncorrected joint gate is still empty when the decoded front has passed.

**Scope.** The reconstructed ramp \((s-2D)_+\) gives the predicted ordered and retarded scalar kernels of Proposition N.238. This is a comparison of responses using measured registrations. It implies no native pulse emitted by the birth, no optical lag between marks and no local realization of the full field algebra. For equal centres and orthogonal half-vectors of lengths 1 and \(1+\epsilon\), either pairing requires a delay at least \(\sqrt{1+(1+\epsilon)^2}\) for a decoded range \(\epsilon\). Thus no constant bounds the joint waiting time relative to the decoded distance over all turning pairs. Even on the ten sightings BD to CE requires a factor about 2.187 before communication.

## Replay

From the research checkout run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.drift_angle
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_drift_angle.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/DriftAngle.lean")
```
