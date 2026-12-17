# What do the inner measurements and the two exterior panels determine?

[Spacetime paper, Proposition N.116](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=312) · [Exterior records and positions](outer_echo.md) · [Frozen predictions](inner_plan.json) · [Comparison](inner_inverse.json) · [Finite identities](InnerField.lean) · [Controls](test_inner_inverse.py)

**2a · Field measurements.** Either group of exterior receivers predicts the mean of eight electric and six magnetic measurements at each of five earlier stops. The predictions were fixed before collecting the direct readings. Conversely, the inner observers determine the transfers and predict both exterior panels. In one release they need a single additional magnetic mean to see a late source. The two descriptions carry the same 17 coefficients on the specified family once that reading is included.

**2b · Agreement.** The two interior schedules emerge from the measured currents. They match the dates inferred independently by P and W from exterior readings. Combining them with [endpoint angles](local_axes.md) and [local clocks](outer_space.json) gives the same nine positions, 36 ranges and five finite differences of mean position. The steps are in material units. This comparison does not calibrate a freely propagating light signal.

## The experiment

Use release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202, run manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The [six rings](phase_chart.json) and [larger trace](outer_chart.json) determine the field support. These simulated follow-ups use the same joint evolution, clocks, comparison of the double and vacancy, allowed contacts, matching events and repeated preparations as the [two exterior panels](outer_echo.md#domain-and-apparatus).

* At each of five matched stops, the inner observers read PK, PV, PW, WZ, VX, XT, VH and WY in their indicated orientations, and the magnetic flux on each of the six incident faces numbered 0 through 5. Use separate copies for different questions. The inner and exterior measurements share a preparation, with no assumption that all observables are jointly measurable. “Inner” refers to the neighbourhood of the nine named sites on this patch.
* Before the moving trials, share the [parked comparisons](inner_pilots.json). On these copies the charge stays at each of the nine sites in turn. Also measure a full strict jump on the parked P preparation. The [prediction rule](inner_plan.py) reads these calibrations and each home’s exterior reconstruction. Its output has SHA-256 **8f2645a6fe73e7dc163e3fb650cade0c98339ce2ec188ac1aab04f277dd21e1e**.
* Repeat each moving experiment with the strict lottery unread and with the source held. The [direct counts](inner_returns.json) pin the forecast digest. The simulator sums the coherent amplitudes through the stop, including direct endpoint electric offsets. It uses no fitted currents. A [further measurement](inner_last.json) takes face three after one extra wait with the charge parked at its terminal. It has separate stationary pilots. This extra test followed the five-stop comparison.

## From outside to inside

For stop \(n\) use the [two impulse identity](outer_echo.md#what-the-two-inversions-need) with \(l=n-n_e+1\) for each contact already visited. Here \(D_e(0)\) includes the direct electric offset. A magnetic flux has no such offset. The strict term has lag \(n-s\) if the source has fired. Each observer uses only their own exterior inversion and the common stationary pilots. The predicted intervals include both pilot errors and the uncertainty of the inferred coefficients.

| Test of the moving trials | P, first | W, first | P, delayed | W, delayed |
| --- | ---: | ---: | ---: | ---: |
| Outside allowance among 70 means | 0 | 0 | 0 | 0 |
| Outside if every transfer is instantaneous at interval end | 61 | 60 | 61 | 60 |
| Outside if the strict contribution is omitted | 9 | 2 | 0 | 0 |

The largest deviation is below 1.6% of the corresponding allowance. The instantaneous control preserves the endpoint transfers \(Q\) and drops the integrated changes \(J\). Thus the inner readings test motion during exchange separately from the endpoint probabilities.

## From inside to outside

The [reverse reader](inner_inverse.py) receives the interior counts and pilots. It has no visit dates, exterior signals, source setting or face chart. The chart is used separately for the proof of exact zeros and to check the inferred incidences.

For transfer on \(i\), the one-step change of magnetic mean is \(c_i/3\), with \(c_i\) a signed incidence row. Thus the integer incidence follows by rounding. Three times the change of the electric difference at \(j\) from lag zero to lag one is \(\sum_f c_{if}c_{jf}b_f\) with \(b_f=h/A_f\). Two rows sharing one face determine its gain including sign. This determines five gains. A diagonal reading and subtraction give the sixth. They agree with \((1/3,1/3,1/3,1/9,1/6,1/3)\) within \(24\epsilon\) at per-mean error \(\epsilon=3\,10^{-7}\).

Subtract the measured flux contribution from the change of the electric mean. With \(\Phi\) the magnetic record,

\[
 Q_i(n)=E_i(n-1)-E_i(n)+\sum_f c_{if} b_f\Phi_f(n).
\]

The strict service acts directly on a different link. The measured flux includes arrivals from outside the inner region. The largest transfer error is below .000011. Each link gives exactly one positive transfer above .031 after errors. This identifies the eight occupied visits without a choice between timetables. The remaining pair YT is empty before interval four and conflicts with XT and WY thereafter. The [separate Y comparison](outer_follow.json) resolves its possible silent visits.

At a given visit the new magnetic signal after earlier terms are subtracted is \(\sum c_i J_i/3\). Each active link has at least one face untouched by the other moving links in its group. For example PW and VX share face two and have distinguishing faces zero and four. This fixes the sixteen transfer and residence coefficients by successive subtraction whenever the strict contribution is known. On the last visit the strict column for the early release has another distinguishing face.

## Why one further mean is necessary and sufficient

Propagate the isolated jump on the [traced faces](outer_chart.json) by the two shears with rational arithmetic. At lags zero, one and two the changes at every measured inner port vanish exactly. At lag three the six magnetic changes for a full jump are

\[
 (0,0,1/324,1/81,1/972,5/486).
\]

* With the jump just after interval two, face five at stop five fixes the fraction because neither possible final group touches face five. Independently, the fifth-stop contrast on face three against the held control is .00617287, within \(6\,10^{-7}\) of \(1/162\).
* With the jump just after interval three the 70 means have rank 16. Holding the source and serving it with the registered lottery give the same early means. After one more wait face three gains \(\lambda/81\). It separates the two preparations and a response at this time also excludes a jump after interval four. The recovered fraction is .4999971 ± .001303. No measurement of this five-stop set alone can recover a free source fraction. The one additional scalar is sufficient on the stated family with its calibrations. Other instruments are outside this minimality claim.

The search allows strict dates two, three and four and any fraction from zero to one. Through stop five the delayed record also permits an earlier source with zero fraction. With the added flux only the correct date survives in each run. The exact integer check of the rounded left inverse bounds its defect including all pilot errors by .006. The early model uses 17 columns. The delayed one uses 16 before the additional reading, with the missing column proved zero, and 17 afterwards.

For fixed dates write \(M\) for the exterior response and \(B\) for the inner response. If \(LM=HB=I\), then \(BL\) carries the exterior differences to the inner ones and \(MH\) returns them. The identities hold on the images. The independent reverse check uses both exterior pilot sets to evaluate the two predicted panels. All 104 differences from the original exterior means are below \(6\,10^{-7}\), at most .24% of their individual allowances. The initial outside-to-inside predictions were blinded. The return calculation uses the already recorded exterior readings for validation.

## What would operator reconstruction add?

[Almheiri, Dong and Harlow](https://arxiv.org/abs/1411.7041) ask which boundary regions allow one to reconstruct a bulk operator while preserving its action on the encoded space. Here a short check separates that question from the recovery of measured averages.

Suppose an injective encoding \(V\) admits exact actions \(L V=V a\) and \(R V=V b\) on one preserved set of encodings. If the two exterior actions commute, then \(Vab=LRV=RLV=Vba\). Hence \(ab=ba\). The [common_action proof](InnerField.lean) uses only injectivity and these identities. For example prepare \((P+W)/\sqrt2\) with W a phase reference. Flip the sign at P, then swap P and K to get \((-K+W)/\sqrt2\). Reversing the order gives \((K+W)/\sqrt2\). An ideal projection on the latter has probabilities zero and one. Two commuting panels cannot each implement the full algebra containing both operations on one such encoding.

The measurements here compare repeated preparations. Recovering the same means at two panels requires none of the operator-action assumptions above. For a stronger experiment, give the observers access to overlapping regions or to time-ordered controls. Test two noncommuting operations in both orders on the same coherent alternatives, together with their common readout. A record of the mean alone leaves this test open.

## Uncertainty and scope

Each new sign setting uses \(2^{66}\) simulated trials, range 256 and the spectral clipping convention of the exterior test. The ideal sampling union bound for 1200 settings at \(2.99\,10^{-7}\) is below \(3.34\,10^{-19}\). The widths are below 20 and component means below 15. With squared absolute amplitude sum below 15, the clipping allowance \(600\exp[-(241/20)^2/2]\) is below \(10^{-25}\). The column error in a row at the true coefficients, including a parked launch and a withheld reading, is at most \(15\epsilon\) from \(\sum Q\le3,\sum J\le5g^2/3\) and the unit strict fraction bound. The numerical integrations are checked against the [independent current calculation](outer_check.json). The sampling bound is conditional on the simulated probabilities. Lean checks the algebraic implications, including the maps on the images. See the [replay commands](RECONSTRUCTION.md#provenance-and-replay).

This result covers selected means on a prepared family. Fixed dates and the 17 coefficients do not give the full operator algebra. [Terminal phase comparisons](light_coherence.md) use different instruments. A common continuum limit of the two reconstructions and an independently calibrated source response of the bulk geometry remain open.
