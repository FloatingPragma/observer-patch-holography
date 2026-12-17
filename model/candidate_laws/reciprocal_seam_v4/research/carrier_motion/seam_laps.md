# How far can one moving charge be read?

**2a · What was measured?** On repeated simulated releases P and K each recover the four location probabilities from the square of one electric contact under four settings per comparison. The same calculation works with unknown incoming fields correlated with the site. It needs a booked circuit, a stop and a spare vacancy. Each home checks its answer against a separate fourth-power test and against location counts.

**2b · Where is the signal?** With the earlier survey, both homes exclude a plane for the first four centres. They agree on the transformed positions and mean velocities. The [surface reconstruction](RECONSTRUCTION.md#the-holographic-target) also gives a full local algebra for one limiting free scalar. A charge can select a pulse in this field under specified controls. Whether the freely moving charge and these pulses measure the same distance remains open.

[Finite proof, N.154](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=362) · [Local scalar reconstruction, N.155](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=363) · [Integer circuits, N.156](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=364) · [Counting at depth, N.157](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=366) · [Lean identities](SeamLaps.lean) · [Repeat the checks](RECONSTRUCTION.md)

## 1 · Registration and controls

Use **20261203-electric-seams-v1**, **level202-r3000**, seed 2026120202. The run manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [registered support](seam_star_source.json) fixes seven rings and the shared contacts of the [outer chart](outer_chart.json). The [raw readings](seam_laps_signs.json) carry both digests. The archive supplies the enrolled network. The ensuing release, apparatus and readings are simulated follow-ups.

Use the [same four visits](seam_star.md#which-data-enter) and the [proposed joint split](../../openwave/joint_field/ACTION.md). Prepare a positive single at P (1549354128). The ordered alternatives after P are 1549354131, 1549354208 and K (1549486176). The spare 1549354209 is vacant. Stop copies after zero to four visits, with a further series recording which site was occupied just before the fourth visit. Keep every result of that earlier measurement. No stop test is applied to a copy that continues. The passive record marks, release and controls are matched independently of the electric readings.

Use the hexagon through P, 1549354131, 1549354130, 1549486177, 1549486179, K and back to P. A full exchange on the first edge followed by the endpoint transposition along the other five writes the difference of the end charges around the hexagon. Route each possible site and the spare to the first two slots and undo the route after the turn. One word for each site has 24, 26, 26 or 26 full exchanges. The [independent calculation](seam_laps_check.py) follows every input label on all nine vertices. The program executes every word in a fixed order. It uses no location reading.

## 2a · The shortest inverse

Make three early turns for each site, wait one passive interval holding the stocks, and add one late turn for each. Give the late turns signs \(s_j\) fixed by address. Let \(u,v\) be the early and late shifts on one contact. For each pair of overall signs \(a,b=\pm1\), record the raw square of \(Y+au+bs_jv\) on fresh copies. Here \(Y\) includes propagation of the incoming field. Form
\[
 C_s=\tfrac18\sum_{a,b}ab\,M_2(a,b)=uv\sum_j p_js_j .
\]
The unknown \(Y\) cancels on each alternative. With all signs positive take \(C_+\), then reverse one site at a time. Each \(p_j=(1-C_j/C_+)/2\). Three independent reversals suffice after calibration since the probabilities sum to one. Keep the hub reversal as a check. No phase or gain is fitted to a location count.

| Home | First contact tested | Working contact | Early and late shifts | Pilot |
| --- | --- | --- | --- | --- |
| P | 1549354208 | 1549354131 | −2/3, −1 | 2/3 |
| K | 1549486272 | 1549486179 | 2/3, 1 | 2/3 |

Both first contacts have zero shifts at these two times. The reader returns no location estimate there. The [tests](test_seam_laps.py) also detect one reversed word, a missing return swap, duplicate settings and missing measurements.

The separate fourth contrast uses the signed difference between two early and one late group and one early and two late groups, divided by 96 as in N.154. This gives \((u^2-v^2)C_s\). At each working contact a comparison of separate squares gives \(u^2-v^2=-5/9\) and the fourth pilot is \(-10/27\). Only this latter test needs unequal magnitudes. The square in the local inverse is a power of one measured electric component. The two limiting surface fields below require their own scalar normalization, subtraction and spatial comparisons.

## 2b · What the observers agree on

The [reader](seam_laps.py) uses each home separately, with shuffled records and its own [earlier survey](seam_ruler.md). Resolve the two marks on each stop relative to that home's passive reference. The [independent clock comparison](seam_clock.md) checks the pairing through the third advance. Continuation for the return and extra wait is supplied. One step is between .0084267 and .0084294 in the calibrated local modular units. There is no common clock origin.

Use the three outer probabilities as coefficients of the three surveyed arms. Their sum weighted by the arm vectors gives the displacement of the centre from the hub. Take successive differences and divide by the elapsed interval on the home clock. The arm Gram fixes distances and bearings. The four common sites give
\[
 x_P=(0,1,0)+(-x_{K,2},-x_{K,1},-x_{K,3}).
\]
For velocities omit the translation and multiply by the measured ratio of K to P intervals, nominally .999996409. The matched bearing and unit arm conditions of the [material calibration](seam_star.md#distance-direction-position-and-velocity) apply.

| [Results](seam_laps.json) | Four squares | Separate fourth contrast |
| --- | ---: | ---: |
| Largest radius of an outer probability | \(3.751\,10^{-7}\) | \(3.038\,10^{-5}\) |
| Determinant of successive differences through stop three | [−.01562729, −.01562695] | [−.015641, −.015613] |
| Lower bound on six times the tetrahedron volume | .00733387 | .007327 |
| Largest discrepancy of estimated centres | \(1.265\,10^{-8}\) | \(1.081\,10^{-6}\) |
| Largest discrepancy of estimated velocities | \(1.861\,10^{-6}\) | .000229 |
| Largest error against 20 reserved frequencies at each home | \(5.13\,10^{-8}\) | \(9.74\,10^{-7}\) |

Entries for errors are upper bounds. Discrepancies of estimates are smaller than the uncertainty in either estimate. The two readers use the same twenty reserved frequencies. Their individual records constrain distributions across preparations. They leave individual paths between detections unresolved.

## Instrument and uncertainty

The Collider generator uses sampling seeds 20261216851 for the first 1,440 bins and 20261216852 for another 480 on the shorter test. Each bin simulates \(2^{68}\) trials in binomial batches. For raw reading \(y\) the intended probability is \((y/64)^k\) inside the range and zero outside, for \(k=2,4\). The generator uses the unclipped Gaussian moment rounded in probability to 15 decimal places. With the [width and displacement bounds](seam_star.md#instrument-and-independent-calculation), including an extra programmed shift of at most \(8/3\), every diagonal mean has magnitude below 7.2 and width below 4.57. Gaussian tails beyond 64, even with absolute exchange weight \(e^{2\pi}\) and the off-diagonal Cauchy–Schwarz bound, are negligible on the scale of the rounding allowance \(10^{-8}\) in raw moment units.

Take per-bin allowances \(\epsilon_2=5\,10^{-7},\epsilon_4=.000135\). Observed rates stay below .006 and .00015. A simultaneous Hoeffding test first allows \(10^{-7}\) above each cap. Bernstein's bound with that increased cap, applied to a deviation \((\epsilon_k-10^{-8})/64^k\), gives total sampling failure below \(4.38\,10^{-25}\) including both tests. This assumes independent trials at the calculated probabilities. It excludes errors of numerical propagation, calibration and the earlier survey. The four-square contrast error is at most \(\epsilon_2/2\), the fourth contrast error \(\epsilon_4/12\). Since the true ratio has magnitude at most one, divide the corresponding error by the measured pilot magnitude to bound the recovered probability error. Carry three such errors for the inferred hub. Intersect the independent hub interval with [0,1] for the signed forecast.

The generator sums coherent exchange histories. The [second calculation](seam_laps_check.json) propagates eight active oscillator directions and the unused vacuum contribution. It checks all 1,920 raw bins, with errors below \(4.71\,10^{-8}\) and \(3.19\,10^{-5}\) respectively. Agreement of two numerical methods checks propagation without supplying a formal bound on floating-point error.

## What the surface field predicts

[Theorem 20.5](../../../../../paper/executable_observer_construction.pdf#page=70) gives the plane field and normal derivative in the limit of many receding patches. N.155 uses a compact time integral for each angular component to reconstruct every real test in the corresponding free scalar diamond. Its [independent checks](test_seam_diamond.py) cover the vanishing time moments, the two reflected depths and an angular truncation bound. Direct double-precision integration lost about \(1.7\,10^{-6}\) at frequency 48. Integrating the powers first and evaluating the moment series at 64 decimal digits recovers both signs within \(2\,10^{-11}\) at the tested frequencies and directions. A finite implementation still needs the tangential derivatives at measured accuracy.

[Theorem 20.20 and Corollary 20.21](../../../../../paper/executable_observer_construction.pdf#page=92) permit merged faces under pattern and cluster conditions. N.156 uses integer circuits on those faces. The conditional Gaussian calibration in the receiving patches, the common held single and the bookings are assumptions. Refinement of this fixed seed is unproved. One common selection gives a variance in excess of the vacuum of \(1-r^2\) in an observable with conditional means \(\pm1\), where \(r=1-2p_P\). Independent choices on the driven patches lose that variance.

The [forecast](seam_laps_range.json) uses only the shorter inverse. At the unmarked return, a symmetric pair of broad pulses selected by the occupancy gives mean normal speed .1865461 to .1865470 in field units. In a different preparation a detector distinguishes four narrow pulses travelling in four chosen directions. At ages five and ten the specified high-bandwidth apparatus predicts a difference above .001138 in the returning site's declaration probability between marked and unmarked preparations. [The calculation](seam_laps_range.py) retains failed and ambiguous counts in the error. These are proposed measurements on the limiting field. No bulk counts were simulated or taken from the archive.

**The next comparison.** Keep the local calibration and the same release. Predict a later range on the field ruler before opening the material and light readings. Changing a control that redirects the emitted pulse while preserving the material trajectory must leave the material reading invariant. A successful communication channel alone cannot establish that matter, light and freely running clocks reconstruct one geometry.
