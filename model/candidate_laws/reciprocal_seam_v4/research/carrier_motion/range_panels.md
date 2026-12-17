# Do two sets of station readings agree in every direction?

**2b · Consensus on a spatial comparison.** In each arrangement the two panels receive disjoint reports. They compare changes between matched sightings in the same calibrated axes. On the complete held radio sample the climb and circle arrangements give positive mean agreement in every projected direction, including after interchanging channel groups. Straight and disperse fail this comparison. The same test passes on all 45 material contrasts of the ten v4 sites.

**2a · What is measured.** The radio reports are archived physical measurements in centimetres. The v4 reports are calculated echoes on a supplied field construction in material units. We compare a dimensionless property of the two reconstructions. Neither the launch apparatus nor the individual reported ranges are identified across the two sources.

[Computation](range_panels.py) · [Receipt](range_panels.json) · [Independent checks](test_range_panels.py) · [Finite lemmas](RangePanels.lean)

## The comparison

Denote the two lists of difference vectors by rows of \(X,Y\). There are \(m\) matched rows. Form

\[
 H=(X^\top Y+Y^\top X)/(2m),\qquad E=(X^\top X+Y^\top Y)/(2m).
\]

The mean product projected onto any unit axis \(u\) is \(u^\top H u\). Strict positivity of \(H-tE\), for \(t\ge0\), implies a mean squared disagreement less than \(1-t\) times the sum of the two projected mean squares on **every** axis. Any plane containing the whole collection on either side would have zero projected product on its normal. The test therefore certifies three independent directions of measured variation. An individual change can still have the wrong sign. Common systematic errors, a shared three-axis calibration or a different assignment of units can affect the interpretation. There is no statistical independence assumption.

For one tetrahedron let \(B\) consist of the four calibrated station rows with their mean removed. For any two sightings let \(d\) be the difference of their four squared-range columns. Subtracting gives \(d=c\mathbf1-2B x\), hence the comparison \(x=-\frac12(B^\top B)^{-1}B^\top d\). Fixed additive offsets in squared range cancel. No target enters the choice of axes, scale, orientation or registration.

The reported vectors use resolution \(10^{-6}\) cm on radio and \(10^{-10}\) material units on v4. Integer leading minors check strict positivity on these rounded vectors. The receipt brackets the least eigenvalue of \(H\) and reports a strict lower bound on the normalized comparison in millionths. For RMS vector errors \(a,b\), Cauchy–Schwarz gives loss at most \(aY_0+bX_0+ab\) in the mean product, where \(X_0,Y_0\) are RMS vector lengths.

## All four radio arrangements

Derived from [Tang, Zhang, Wang, Lian and Zhang (2025), Figshare v1](https://doi.org/10.6084/m9.figshare.28121846.v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [archive reader](range_comparison.py) verifies SHA-256 c681273c7a7fdda12aaee8c3c8c62c30a4f48f58071fe8eb06e5323c49e151d0 and checks each of 480 frames against its exported distances. We use all 3,360 station-to-label columns. No application code from the archive is executed.

Use the supplied station box. The zero-based rows 0, 2, 5, 7 form one parity class, the remainder the other. Assign channels 2 and 4 to one group, 3 and 5 to the other. Average the two squared readings per station. Repeat with the channels interchanged. The full test in each arrangement keeps the seven labels at all fifteen even-numbered visits. The 5,460 pairwise changes among those 105 sightings include differences between labels and between visits. These changes share records. This checks a spatial configuration and gives no claim about three-dimensional movement of any single label, velocities or elapsed time.

| Arrangement | Lower bound on \(t\) in both assignments | Worst lower bound on mean product, cm² | With half-unit perturbations, cm² |
| --- | ---: | ---: | ---: |
| Climb | .115844 | 9,051 | 5,925 |
| Straight | −.660884 | −38,846 | −42,330 |
| Circle | .065458 | 4,751 | 1,423 |
| Disperse | −.029708 | −3,842 | −8,212 |

For both failing arrangements the *upper* bounds on the least eigenvalue are negative in both channel assignments. Reversing the correspondence in one panel gives a negative upper bound in all four arrangements. Separate comparison with the archive's scheduled reference differences yields \(t>.4\) for each individual panel in climb and circle. Those reference files are read after panel scoring. No measured ground-truth precision is assumed.

**Sensitivity.** A perturbation of at most half a centimetre changes a reported square by at most \(r+.25\) in numerical centimetre units. Each axis coefficient on a box of side \(L\) has magnitude \(1/(4L)\). The vector change at a sighting is therefore bounded by \(b_i=(\operatorname{mean}r+.25)\sqrt{\sum L^{-2}}\) over that panel's reports. The RMS difference error is at most \(\sqrt{2\sum b_i^2/(n-1)}\) for \(n\) sightings, by expanding all pairs. Add \(10^{-6}\) for output rounding. This is an illustrative resolution test at fixed calibration. It supplies no bound on the physical propagation error.

**Joint calibration sensitivity.** Also allow every station to shift independently by up to half a centimetre in Euclidean norm. Its centred four-row calibration changes by a matrix \(F\) with operator norm at most 1 cm. The shortest box side \(L\) is the original least singular value, in cm. The centred measurement equation is square on the three-dimensional subspace orthogonal to the all-ones column. Its inverse changes the range-only answer by at most \(\|F\|/(L-\|F\|)\) times that answer's norm. Replace the range error \(a\) above by \((a+X_0/L)/(1-1/L)\), and similarly for the other panel. On the full columns, lower bounds remain above 5,058 and 569 cm² for climb and circle. This is conditional on the stated perturbation sizes.

**Exploratory screen.** Each tetrahedron also checks its own redundant equation for mean squared range, equal to squared distance from its centroid plus mean squared station radius. Keep a sighting if each panel's absolute residual lies below its own odd-visit median. This screen was explored after inspecting the full samples. It admits 23/24, 19/12, 18/16 and 20/19 sightings respectively under the two assignments. Disperse then gives \(t>.4015\) on that subset. Straight fails the interchange control. The subset uncertainty figures condition on fixed membership.

## The ten material sites

The [two echo tables](strand_range.json) come from observers A (1597171498) and E (1597171516) on the [strict release](BIRTH.md). Level 202 radius 3000, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The ten sites are unordered pairs of the five holders. The [pilot frame](birth_track.py) uses a two-coordinate centre and half the separation. This is a calibrated material description. The third direction can describe internal separation.

For each contrast remove both sites. Split the eight other pilot standards into four and four to maximize the smaller centred singular value, breaking ties by fixed labels. The worst such singular value exceeds .184. A and E receive different rows. Interchange their assignments. Each test withholds both target coordinates and their mutual range. Standards can recur in other contrasts. The [echo construction](strand_range.py) and the material calibration share the same guide. Their distinct readings need not be independent samples.

All 45 contrasts together give \(t>.999999\) and mean product above .09271 squared material units in both assignments. The largest interpanel vector error is below \(2.88\,10^{-10}\). Removing the internal echoes leaves the two panels close but destroys the positive bound at this resolution. Their discrepancies from the separate pilot differences then exceed one unit on some contrasts. The test distinguishes rank from agreement alone.

## Replay

From the research repository root, with the Figshare archive supplied as the argument, run

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.range_panels" "$archive" | cmp - "$k/range_panels.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_range_panels.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RangePanels.lean")
~~~
