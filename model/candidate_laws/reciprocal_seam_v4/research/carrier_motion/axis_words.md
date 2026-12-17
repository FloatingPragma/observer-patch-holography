# Predicting volume from one observer’s screen records

**2a · The question.** A receiver on the screen sees only local labels on its own clock. From their frequencies, can that receiver predict the space spanned by five later visitor detections elsewhere? Yes, for the registered seven-site experiment below. The answer changes with the preparation even at fixed total exchange. It is a prediction about repeated releases. A single record of six labels cannot specify a random trajectory.

**2b · What the observers share.** Both receivers predict the same distribution of later measurements. Each obtains its own frame from signed detector comparisons. They can disagree on orientation and still agree on both volumes. Inferring the proper volume of everything inside a radar boundary requires a separate calibration. [The causal count below](#a-volume-from-two-intervals-on-one-clock) states a sufficient condition with no assumed spatial curvature.

[Reconstruction paper, N.207–211](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=431) · [Direct weights and predictions](axis_volume.json) · [Independent release](axis_checks.json) · [Binary detector](axis_charge.json) · [Lean implications](AxisWords.lean)

## What the receivers predict

Sites 7 and 1 are holders 1370899760 and 1370901816. Each repeats the same preparation and records the label at home at local writes 9, 18, 27, 36, 45 and 54. The outcomes are vacancy, visitor and neutral upper. Keep the 729 word frequencies. On separate copies the teams calibrate six directed displacements. On a **fresh** copy, with no early measurements, ask for the visitor’s position at 57, 60, 63, 66 and 69. Preserve the order and the effects of the five measurements.

Write \(H\) for the volume of the convex hull of the five positions. Write \(J\) for the absolute four-dimensional simplex volume of the five events, including their time separations. \(H\) uses cubic material lengths. \(J\) adds a local write as the time unit. Neither refers to an assumed volume of the whole universe.

| Measured current across 34 on neutral copies | Total ordered exchange | Chance \(H>0\) | Mean \(H\) | Chance \(J>0\) | Mean \(J\) |
|---:|---:|---:|---:|---:|---:|
| +1 | 6 | 20.1670% | 0.0188793 | 19.5548% | 0.0187184 |
| −1 | 6 | 18.8688% | 0.0179694 | 18.2009% | 0.0172194 |

Use the [opposite-current preparations](../../openwave/row_23/neutral_stress.md) \((040440\pm i\,044040)/\sqrt2\). The results persist after pooling each arm equally with its label complement. In that control all individual neutral site frequencies on unprobed copies are one half. The full local words distinguish their currents. Other correlations can change the volume readings even when the local stress readings agree, as the [independent control](../../openwave/row_26/path_volume.md) shows. The visitor explores a fixed frame. A change of the distribution of places visited does not establish a change of metric.

### The direct calculation

Let \(p_w\) be the frequency of local word \(w\), in lexicographic order on \(0,1,4\). The [four fixed rows of scores](axis_volume.json) are in that order. For each row multiply its integer entries by the frequencies, sum, and divide by \(2^{34}\). The four results give

\[
 \Pr(H>0),\qquad 6\,\mathbb E H/d,\qquad
 \Pr(J>0),\qquad 8\,\mathbb E J/d .
\]

Here \(d=\sqrt{2/5-2/(5\sqrt5)}\) comes from the independently measured directions. The [calculation](axis_volume.py) uses neither launch parameters nor a sample of later positions. The signs in the scores are essential. Each absolute bias is below \(4\times10^{-7}\) in the displayed units for **every** allowed repeatable preparation. The bound includes the propagation and score rounding errors. The [simulated counts](axis_tapes.json) give a separate check. At \(2^{51}\) trials per setting the total error per displayed result is below \(2\times10^{-6}\) with simultaneous counting confidence at least 99.9% over two receivers, four readings and eight preparations, conditional on calibration. Each allowance adds the score range times \(\sqrt{\log(128/.001)/(2N)}\) to its bias. The large sample is a numerical precision test.

[The integer certificate](axis_words.py) uses intervals for the registered exchanges and exact integer products for the detector effects. The dual real coordinates of the 729 effects give a table \(A\) with 400 columns. A rounded left inverse has residual below \(8\times10^{-6}\) including propagation error at both homes. Thus each home can predict every specified effect \(t\) on the twenty possible neutral words by \(t(A^\top A)^{-1}A^\top p\). In particular each home’s probability law determines the other’s on the realizable family. No operation on arbitrary unrelated histograms is claimed.

End the survey at 45. The 243 shorter-word effects and the four volume rows have rank **247** at each home. The inverse residuals for the transpose are below 0.027. Thus one can vary any one of the four readings while keeping the other three and the entire shorter record law fixed. The perturbation is traceless because the prefix probabilities sum to one. A small change in either direction from the uniform preparation remains admissible. Six is also the shortest fixed ternary schedule that could span all 400 comparisons. This latter counting argument alone would not decide any specific volume question.

### A simpler detector

[Proposition N.209](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=434) uses just **“Is the visitor here?”** at writes 6, 12, …, 48. Preserve coherence on a miss. Measuring all three outcomes and forgetting which neutral label occurred would change the experiment.

* The sum of the fifteen neutral transpositions commutes with the registered charge comparisons. Its multiplicities are 1, 5, 9 and 5. Hence their real dimension is at most \(1+25+81+25=132\). The [binary certificate](axis_charge.py) reaches 132 at both homes. Seven binary readings on one schedule could span at most 128.
* **Earliest complete survey on either leaf.** Ask at visits 1, 2, 3, 4, 5, 6, 7 and 9, skipping 8. For site 7 this gives local writes 1, 4, 7, 10, 13, 16, 19 and 25. For site 1 use 3, 6, 9, 12, 15, 18, 21 and 27. The ranks are again 132 with residuals below 0.0015. The absolute bias bound for this shorter survey is 0.000025 per site probability. To finish by visit 8 with eight distinct readings one has to read at every visit. The first probability is independent of the neutral launch. After a hit the probability of a hit on the next visit is fixed. Thus only prefixes ending in a miss add independent effects and the rank is at most \(1+1+2+\cdots+64=128\). This minimum concerns all charge histories under a fixed schedule. Specific volume readings can require less.
* For the chosen cadence only the seven probabilities at 57 are needed. During one three-write period each link occurs once on a tree. From one measured site to another there is at most one route. A visitor crossing has probability \((g\sin\omega/\omega)^2\), where \(g=\pi/4\) and \(\omega^2=g^2+1/216^2\). Multiply those two-site probability maps in contact order. Four transitions give the full five-position distribution. The seven rows in [the receipt](axis_charge.json) give all four volume expectations conditional on the first detection. The certified home score bias for each initial site is below 0.000003.
* Keep the measurement at 60 and discard its outcome. Two [matched controls](../../openwave/row_26/path_memory.md) agree on **every** five-position word and give return probability 0.312504 at 63 given site 7 at 57. Omit the measurement instead. The returns split to 0.197440 and 0.192871. Both earlier instruments predict that difference, with absolute conditional bias below 0.00003. This comparison uses the calibrated rates. A change of the monitoring protocol can reveal information absent from the original volume readings.

## Where the third direction enters

The [signed survey](axis_bulk.py) uses the two-turn colour apparatus on separate stopped copies. Full booked exchanges carry the visitor through the selected endpoints and are undone. One team reads the ends at slots 1, 3, 5 and the other at slots 2, 4, 6, 7. Each obtains 21 signed inner products, with \(2^{27}\) simulated trials for each. On both panels the smallest eigenvalue of the measured three-arm minor exceeds 0.10 after subtracting three simultaneous error radii. The angular risk is 0.001 across all 42 settings. The rank-three port response and its discrete dot alphabet are calibrations. The positive lower bound on the minor uses the raw readings.

Correct for orientation. On links 12, 23, 34, 45, 56 and 37 the measured arms are \(a,b,a,c,a,-c\). The three unit arms satisfy \(a\cdot b=a\cdot c=-b\cdot c=1/\sqrt5\). Their Gram determinant is \(d^2\). In their oblique basis, positions relative to 1 are

\[
 (0,0,0),\ (1,0,0),\ (1,1,0),\ (2,1,0),\
 (2,1,1),\ (3,1,1),\ (1,1,-1).
\]

Three shared transfers and site 7 fix the frame correspondence up to the chosen convention for reflection. These points occupy **two layers**, \(x-y-z=0,1\). Removing their alternating height gives a planar survey. The experiment establishes a three-direction material comparison on this finite domain. It provides no evidence of an indefinitely deep stack of layers.

For the unmonitored position comparison, the accessible hull on writes 0 through 5 has volume \(0,0,0,2d/6,4d/6,5d/6\). The new sites are 7, 3, 2, then 1 and 4 together, then 5, then 6. The contact order bounds the support. Both receivers resolve all these arrivals across eight preparations. They align the mean positions and their changes per write with maximum component discrepancy below \(2\times10^{-11}\) using theoretical rates. Growth of coverage here says how far the signal has reached.

The [forward check](axis_checks.py) exponentiates the registered layer generators directly. It tests all 16,807 ordered outcomes including structural zeros. The largest total variation discrepancy over eight preparations and both homes is below \(5\times10^{-12}\) using the rounded trit rates and \(7\times10^{-7}\) in the particular multinomial replay. A conservative simultaneous event allowance for the full trit inversion is 0.0025 at counting risk 0.001. In fact the frequency error in Euclidean norm is at most \(\delta=(1+\sqrt{\log(16/.001)})/\sqrt N\) by bounded differences. One draw changes this norm by at most \(\sqrt2/N\), and the mean norm is at most \(1/\sqrt N\). Projection onto trace one gives a traceless error, so the largest event error is at most \(\sqrt{10}(8\times10^{-6}+9000\delta)\) by the trace and Frobenius norm bounds. A numerical inversion can give tiny signed errors at impossible outcomes. Direct volume scores have much tighter bounds.

The [electric comparison](axis_light.md), [two local clocks](axis_clock.md) and [relative velocity of two tags](axis_pair.md) test parts of this interpretation on Level 2. Their clock conversion and light service cannot be imported into the Level 202 release without a comparison on the same events.

## From the free field to proper volume

The [two surface channels](RECONSTRUCTION.md#one-surface-history-and-the-growing-ball) generate the 3+1D free scalar observables in the reconstructed diamond in the stated Gaussian limit. At energy \(E\), tangential momentum \(p\) and \(q=\sqrt{E^2-|p|^2}\), a value channel \(A\) and signed normal channel \(B\) give the transverse continuation

\[
 \Phi(z)=\cos(qz)A+\frac{\sin(qz)}q B .
\]

The continuous value at \(q=0\) is \(A+zB\). A single instantaneous sky or an unsigned value cannot separate the two reflection sectors. The finite guide tests the information needed for measured predictions. It does not realize this entire field limit.

[Proposition N.210](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=435) takes the flat calibration, unit signal speed and two marks on the central observer's clock separated by \(2R\). The slice at offset \(t\) is a ball of radius \(R-|t|\). Thus

\[
 V_3(0)=4\pi R^3/3,\qquad V_4=2\pi R^4/3 .
\]

Knowing the scalar readings in the diamond and fixing its proper volume are separate questions. To see this, replace the flat metric by \(\Omega^2\eta\) and the scalar by \(\Phi/\Omega\), with \(\Omega=1+\alpha z^2/R^2\), \(0\le\alpha\le1\). The normal derivative of \(\Omega\) vanishes on the plane where \(\Omega=1\). The value and derivative measurements there agree in every member, as do all plane clocks and the causal order. Yet the midpoint volume relative to the flat answer is

\[
 1+3\alpha/5+9\alpha^2/35+\alpha^3/21 .
\]

Two arrivals compared with a stationary clock halfway out along the normal give a rate ratio \(s=1+\alpha/4\). Within this family that one comparison fixes the volumes. More general calibrations require a wider comparison. This example alone says nothing about which calibration the full law selects.

## A volume from two intervals on one clock

**2b · A sufficient measured premise.** Count the *distinct matched events* between two marks of the central receiver. Repeat with the endpoints moved outward on the same clock. In a static survey let \(r_i\) be half the measured round trip to cell \(i\), \(s_i\) its clock rate relative to the receiver, and \(\lambda_i\) an independently calibrated reporting rate per unit proper volume per local duration, including detection efficiency. No independence of entries is needed for the mean. Assume coverage and matching on that domain.

If the marks are \(2R\) apart the available duration at \(i\) is \(2s_i(R-r_i)_+\). Let \(N_i(R)\) count reports in this interval. For rest volumes \(v_i\) the corrected count has expectation

\[
 C(R)=\sum_i\frac{\mathbb E N_i(R)}{\lambda_i s_i}
     =2\sum_i v_i(R-r_i)_+.
\]

[Proposition N.211](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=436) and [the Lean calculation](AxisWords.lean) give the volume through \(R\) on a delay grid with spacing \(h\) and \(R\) on the grid,

\[
 V_{\le R}=\frac{C(R+h)-C(R)}{2h}.
\]

For arbitrary delays this is bracketed by the volumes through \(R\) and strictly below \(R+h\). Absolute count allowances \(e_0,e_1\) cost at most \((e_0+e_1)/(2h)\) including calibration effects in the two counts. In a smooth static spherical survey where the radial proper increment is \(s(r)\,dr\), the area of the radar boundary is \(C''(R)/(2s(R))\). This gives a separate area comparison for exterior information capacity. It does not require fitting the unit of area to the information reading.

**What needs testing.** The area test needs the reporting rate fixed without using that area. Otherwise rescaling \(v_i\) and inversely rescaling \(\lambda_i\) preserves all the mean counts. A journal timestamp supplies neither comparison. One could calibrate the same reporters on small cells with independently measured lengths, then withhold a larger union, compare both receivers and vary the reporting schedule at fixed cell geometry. A loss of unique event matching or a rate change would spoil the inference. No such proper-volume calibration is inferred from the seven sites.

For gravity, [the small-ball implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L102-L125) takes stationarity, the bulk entropy response to measured stress and the area change at fixed proper volume on one construction. These imply the rest-frame Einstein relation. The [finite information comparison](rim_budget.json) and an independently measured boundary are useful premises to compare. The volumes of visited positions alone discharge none of those three equalities. The [two local clock modes](axis_clock.md) belong to a different guide.

## Evidence and replay

The archive supplies the contact registration and priorities. The simulation uses release **20261203-electric-seams-v1**, campaign **20261213-v4-r13952-01**, Level 202, radius 13952, seed 2026120202, shot 0, entry 1235. The mounted manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [certificate](axis_words.json) binds the extract digests, holder names, contact layers and exterior balance. Use three neutral uppers and three vacancies on sites 1 to 6 and a single colour visitor at 7 with [balanced exterior](../../openwave/row_27/visitor_balance.md). The [sampler](axis_tapes.py) uses full layer exponentials. The [decoder](axis_bulk.py) uses the known exchange blocks and angular calibration. The [five-position calculation](axis_future.py) uses all ordered outcomes.

The records are simulated follow-ups. The launch ensemble, calibrated operations, repeated copies, detector access and matching of local writes are supplied. A write is counted from release by the named observer, including waits. The experiment supplies no common time origin or universal conversion to proper time.

Run from the repository root. The first two commands with a module name use the mounted registration. Omit the mounted flag to replay from the pinned extracts. Check numerical predictions within the test tolerances across linear algebra libraries.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.axis_words" --mounted
.venv/bin/python -B -m "$m.axis_tapes" --mounted
for item in axis_bulk axis_future axis_checks axis_volume axis_charge
do
  .venv/bin/python -B -m "$m.$item"
done
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"/test_axis*.py
(cd Lean && lake env lean -DwarningAsError=true "../$d/AxisWords.lean")
~~~
