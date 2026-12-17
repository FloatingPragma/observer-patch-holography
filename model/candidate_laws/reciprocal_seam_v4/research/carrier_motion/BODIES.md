# Can two moving tags share one three-dimensional space?

**[Two moving tags from one home history](#two-moving-tags-from-one-home-history).** Each end separately recovers the joint statistics and a common clock pair. A monitored example requires three directions for each tag.

**[Level 202 follow-up](ENDS.md)** A different preparation separates the two ends' signed readings. Both observers can test their distances even when the two tags' separation is held fixed.

**Yes, on a five-holder Level 2 guide and for the calibrated signed range.** The observers identify a colour and a weak lower separately. All ten distances between occupied holders are measured in both orders. Each tag can end at three linearly independent displacements with the other back at its starting site. The two earlier observer frames predict both positions, the direction from one tag to the other and both velocities. The third component here is a displacement of either tag, independently of the other's final displacement.

[Spacetime paper, N.7](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=123) · [Finite proof](Bodies.lean) · [Spatial calibration](README.md) · [Registration](registration.json) · [Detector and replay](bodies.py) · [Measurements and velocity table](bodies.json) · [Independent checks](test_bodies.py) · [Level 202 comparison](BIRTH.md)

## 2a · How can the two tags be identified?

Use the same five holders as the [single-colour experiment](README.md#why-it-is-the-slow-band) and the [five-colour gravity comparison](../../openwave/row_26/five_chart.md). The loads and electric boundary of the new preparation differ from those experiments. The registered Level 2 path is in `20261203-electric-seams-v1`, seed 2026120113. The mounted manifest SHA-256 is `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. The archive SHA-256 is `81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb`. The archive gives both neighbours' receipts for every bridge, port pair and priority. All moving records below are simulated follow-ups.

| Name | A | B | C | D | E |
| --- | ---: | ---: | ---: | ---: | ---: |
| Holder | 152 | 288 | 291 | 290 | 153 |
| Launch | colour | vacant | vacant | vacant | lower |
| Ports to next holder | 2 to 1 | 2 to 0 | 3 to 10 | 1 to 2 | |
| Priority | 25 | 24 | 23 | 4 | |

The colour contributes +1 in charge thirds and the weak lower contributes −3. The three other sites are vacant. Fixed colours at 146 and 159 supply one unit each to 158, which supplies two to 153. This closes the boundary for **every** placement. There is exactly one member of each moving class under all free exchanges. No continued particle identity through a creation or annihilation is needed.

Start each holder's count with its release record. Match the following continuing writes, including waits. An active contact visits DE, CD, BC, AB in that order, repeated. Read only the chosen terminal copy. After surveying the first 40 counts we chose **write 19** for the resolution of rare outcomes from AE. This is an apparatus choice. The smallest of the twenty computed probabilities is .0117533. The numbers are Born probabilities from [v4](../../SPEC.md), with a separate [two-by-two calculation](test_bodies.py) that checks each one. No flight after release is booked. No proper time or common epoch is inferred from the count.

**Observer 152** uses presence reports from the five holders. **Observer 153** uses both ends of each of the four electric contacts. For cut k let u and v tell whether the colour and the lower respectively are to its left. The outward reading in the direction of E is u−3v by summing the five-holder charge balance up to the cut. Read the following table from left to right.

| Electric reading | Colour to left | Lower to left | Coefficient s of this link in the vector from colour to lower |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 1 | 1 | 0 | 1 |
| −3 | 0 | 1 | −1 |
| −2 | 1 | 1 | 0 |

Thus the electric reports alone locate both tags and order them. This works for this inventory and boundary. Two undistinguished colours with charge +1 would defeat this detector.

## 2b · Do the two tags measure the same distance?

Before using positions, assign every possible cut string its four coefficients s. With the [rank-three slow band](README.md#why-it-is-the-slow-band), let Jₚ be the difference of the two opposite colour filters at port p. For the four port pairs p,q use the signed detector

    T = Σₖ sₖ (Jₚ − J_q)/2.

On separate copies prepare the top eigenpolarization of T for each possible string. All settings are chosen in advance. Keep the terminal cuts and the result of a filter on the received colour. For each port, subtract the joint pass probability of its opposite from its own joint pass probability and divide by the frequency of that string. Weight the results by the indicated half-differences. In [the deposit](bodies.json), `terminal` gives each string with its corresponding setting and joint rates. This experiment needs a common calibrated colour reference and a coherent preparation.

Every visit, including exchange with the lower, acts identically on all three colour components. The electric phase also agrees because each component carries the same charge. Therefore conditioning on either tag's position preserves the colour polarization, even when several histories contribute to the same outcome. The code checks the complex amplitudes of all three components.

Write dₖ for the [single-colour displacement](README.md#2b--what-makes-three-directions-necessary). The earlier filter calculation gives T = −i[Σ sₖ dₖ]×. Its extreme eigenvalues are plus and minus the norm of that vector. The [cut identity](Bodies.lean) telescopes it to **X_lower − X_colour**. This connects a directly scored signed reading to two positions measured separately, without a convention about the size or centre of a pair.

### What would rule out a plane?

Set a = (1 + 1/√5)/2. The following are the squared ranges. In both orders the conditional detector replies agree with these values within 10⁻¹⁰.

| From | A | B | C | D | E |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 0 | 1 | 1+3a | 1+5a | 3a |
| B | 1 | 0 | a | 3a | 1+a |
| C | 1+3a | a | 0 | a | 1+a |
| D | 1+5a | 3a | a | 0 | 1 |
| E | 3a | 1+a | 1+a | 1 | 0 |

Use the scalar ranges alone. The inner product of the vectors from i to j and k is (Dᵢⱼ²+Dᵢₖ²−Dⱼₖ²)/2. With A as origin take B, C and D. With E as origin take D, C and B. Both Gram determinants are **(1−1/√5)/40 > 0** by [the finite identity](Bodies.lean). Every Euclidean realization of these readings needs at least three dimensions. The slow-band construction supplies three. A fixed detector normal to the first two steps also measures a component of magnitude √((1−1/√5)/8) whenever the tags straddle CD, with sign given by their order. It reads zero otherwise.

Compare BE, CE, DE with the launch AE. The lower has returned to its original position in the terminal report. The colour has three independent displacements. Conversely AD, AC and AB give three independent displacements of the lower with the colour at A. The six joint differences span two copies of the **same three-dimensional space**. This states a property of the support of the readings. The two tags interact and their outcomes need not be statistically independent. A terminal return tells us nothing about an intermediate departure.

**Precision.** Assume absolute error at most 10⁻⁷ on every joint and conditioning probability, with settings and cut identities fixed. The error in a signed conditional difference is bounded by 3ε/(.01175−ε). Four half-differences give range error δ ≤ 12ε/(.01175−ε). The largest range is below 2.15, hence the error in either three-by-three Gram matrix has operator norm at most 4.5δ(4.30+δ) < .002. Their smallest eigenvalues exceed .00347 and .00398 respectively. A plane still fails at that precision. The bound assumes reliable calibration and enough copies. It is separate from numerical roundoff.

### Which transformations and velocities agree?

Use the nine [polarization exchanges](README.md#independent-frames) between 152 and 153 and their common record of A. They fix one orthogonal map R and one translation t before the two-tag readings are examined. For either tag with cumulative indicator u, its position relative to A is Σ(1−uₖ)dₖ. The two teams find X₁₅₃ = X₁₅₂ R + t. Subtract the release position and divide by 19 matched local writes. The means transform by R alone. The worst numerical discrepancies in position, velocity and direct range are below 10⁻¹⁰. The [twenty velocity pairs](bodies.json) are under `comparison.means_per_write`, with A through E numbered 0 through 4. They are endpoint differences per write. Repeatedly reading an intermediate position would define a different experiment.

### A future reading that needs the joint reports

Use equal mixtures of AC and BE in one arm and AE and BC in the other. The first letter names the colour. Every single holder has the **same distribution of its initial label and its two incident readings** in the two arms. Comparing holders changes what is known. The mean squared ranges are 1+2a and 2a respectively. Using only each tag's marginal position distribution loses this difference of one squared unit.

Predict what 288 will record towards 291 at write three. The one-unit upper bound on a single displacement and connectedness force the guide from the measured distances. Exactly four candidate contacts remain. The visit priorities are supplied. Isolate DE with initial electric reading +1 and the lower at E. The exchange probabilities are p = .49996645 with D vacant and q = .49976143 with a colour there. The squared electric cost changes by 3 and 8 respectively in the numerator of the v4 price. The [analytic replay](test_bodies.py) checks both rates.

A reading of −3 on BC requires a colour at B and a lower reaching C, followed by their exchange. In the first arm the lower must cross DE and CD. In the second it must stay at C during the CD visit. The predictions and the full three-visit experiment give the following results.

| Mixture | Prediction | Frequency of −3 in the numerical replay |
| --- | ---: | ---: |
| AC or BE | p²q/2 | .062462 |
| AE or BC | (1−p)q/2 | .124949 |

The [gap exceeds .062](Bodies.lean). This tests the joint placement, the identified neighbours and the ordered local operation. Other metrics giving the same neighbours could pass this last test. The signed range comparisons exclude a plane.

## Why all twenty readings have positive probability

The [integer replay](support.py) bounds the error from replacing the exact v4 gate on this guide. Its [certificate](support.json) lists all twenty numerators in holder order, followed by the two isolated calibration probabilities. Each entry divided by 10³⁰ differs from the exact probability by less than 3 × 10⁻¹². In particular the smallest probability exceeds **.01175331**. The two isolated bounds give p < 1/2 and q > .499, as required by the [proof of the gap](Bodies.lean).

* Alternating sums in π/4 = 4 atan(1/5) − atan(1/239) enclose the exchange coefficient within 10⁻¹⁵ of the chosen rational. Since the norm of I−S is at most two, integrating the difference of the two unitary evolutions gives an operator error at most 2 × 10⁻¹⁵ per visit.
* The electric numerator is at most 36. Adding the exchange term bounds the rational generator norm by 36/108 + 2g < 2. On a Hermitian generator the unitary in the integral remainder has norm one. The degree-20 Taylor sum therefore has error at most 2²¹/21!.
* Every sum is evaluated exactly in integer real and imaginary parts before rounding once per visit to a grid of 10⁻¹⁵. The 40 real components together incur norm error below 4 × 10⁻¹⁵. The code checks that every input vector has norm at most 1.0001. Hence the new error per visit is below 5 × 10⁻¹⁴. The exact step preserves the norm of any previous error, so nineteen visits give error below 10⁻¹². Multiplying by the sum of the two amplitude magnitudes gives the probability bound.

These are bounds for the registered operation. The separate precision calculation above concerns errors in the reported frequencies.

## Two moving tags from one home history

**2a · What does one observer need to read?** Use the same Level 2 guide, boundary, two tags and release AE as above. All 320 primary records were sealed. The [local trials](end_records.json) are calculated continuations. Each team uses just its own three-outcome label on the moving preparation. Observer 152 or 153 can ask at one or two stops on each fresh trial. Record vacancy, colour or lower. Retain every result of the first reading when making the second. A sweep comprises four continuing writes including waits, with DE, CD, BC and AB active in order. The survey of the five positions, the operations and the phase at which each question begins are calibrated inputs.

[Proposition N.184](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=401) gives the shortest history for **all** comparisons on the 20 ordered placements in this class of questions. With twelve sweeps, 13 single stops and 78 pairs give 741 outcome probabilities. Linear combinations of those probabilities predict the expectation of any of the 400 independent real comparisons, including a specified sequence of later interventions. At eleven sweeps the span is at most 398. The argument has two parts.

* The [integer calculation](end_span.py) evolves every placement column by the [bounded Taylor calculation](support.py) and checks two proposed inverses with rounding bounds. Both [certificates](end_span.json) give a maximum absolute row sum of the inverse defect below 0.089. [Lean](EndHistory.lean) proves the implication for distinguishability and uncertainty. With exact calibration and local probability error ε the guarantees are 2015ε per diagonal probability at 152 and 1813ε at 153.
* Separate sharp snapshots at the same phase of the sweep have an ambiguity even when shared at every sweep. Two stationary mixtures with the same simultaneous end statistics give the interior report BC with probabilities 0.09369 and 0.03074. Retaining a second local reading changes a joint frequency between these preparations by over 0.044 at each end. The [control](end_path.py) constructs the mixtures. In another control, opposite relative phases of AE and AD preserve the entire starting position distribution and change a predicted probability at the next visit by more than 0.999.

This is a finite counterpart to the [surface strip result](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=363) in its use of repeated local comparisons. The result concerns expectations obtainable from repeated preparations. A single local outcome need not disclose the distant outcome. The exact minimum concerns this complete menu, this order and this one colour class. Asking only about selected positions can require fewer stops.

**2b · Which readings are simultaneous in the two histories?** Both homes know the release. Each begins separate trials at four privately named appointments between zero and six whole sweeps from release. The [reader](end_history.py) sees no elapsed counts. It measures the weights of the sweep modes at release by the local inverse. Average the release over whole sweeps for the clock reference. The two most heavily weighted modes have a relative phase advance of 0.88541 radians per sweep. The modular flow on this pair gives 28.58 to 28.72 units per sweep at absolute probability allowance \(10^{-10}\), with the prescribed orientation and branch. The seven candidates for the elapsed count have distinct phases. The third line misses the same modular conversion by over 0.22 radians. This clock reading has a stated algebra and horizon.

| 152’s mark | 153’s mark | Recovered elapsed sweeps | Mean squared separation on unmonitored copies | A possible monitored report |
| ---: | ---: | ---: | ---: | --- |
| 0 | 0 | 0 | 2.17082 | AE |
| 16 | 26 | 1 | 2.19064 | BA |
| 85 | 71 | 3 | 2.40909 | CB |
| 37 | 45 | 4 | 1.88504 | DC |

The [two local reconstructions](end_history.json) agree on both mean positions, with maximum frame discrepancy below \(1.55\times10^{-11}\), and both velocities per sweep, within \(2.52\times10^{-11}\). The [nine signed pilot comparisons](flight.json) and the shared origin fix the orthogonal transformation and translation before looking at the moving tags. Reversing a frame coordinate misses by over 1.36. Both homes predict all twenty placements on the reserved write 19 trials and at write 85, beyond either observation window. The largest absolute discrepancy from the separate propagation is below \(2.35\times10^{-11}\). These are numerical errors on calculated probabilities.

[Proposition N.185](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=403) gives an individual path prediction when both tags are **recorded** at every mark, with timing calibrated on separate copies. The last column has probability greater than 0.0047541154 by the integer bound. Its four electric strings independently recover both positions. Write the first three link vectors as \(d_1,d_2,d_3\). The colour follows them in that order. The lower takes \(-d_2-d_3,d_1,d_2\). Their determinants have opposite signs and common square \((1-1/\sqrt5)/40\). Both paths require three directions. The same slow band supplies the upper bound on these responses. Divide the three steps by one, two and one sweeps to get the velocities. Omitting the two intermediate readings changes one terminal rate by over 0.236. The two columns of predictions refer to different instruments. [All path checks](end_path.json)

**2a and 2b · What survives counting noise?** The [count experiment](end_counts.py) uses a longer history of 24 sweeps for precision with modes fixed by the independent calibration. The [local histograms](end_sample.json) represent 2²¹ trials per question, 5,452,595,200 in aggregate. They were drawn directly as multinomial counts on the same five holders. This is a substantial copy requirement. Use the score range for every setting in a simultaneous 99% Hoeffding bound. Bound every pair of appointments before ordering by phase. Two independent histograms contribute two sums of squared ranges to each difference. Adding separate position error radii would leave the lower’s third direction unresolved at 152. With the direct bound the least singular values of the three displacement rows exceed 0.027 for the colour and 0.0032 for the lower at both ends. The [sampled results](end_counts.json) distinguish three directions even in the mean motion. At write 137 the twenty held rates agree within the simultaneous allowances. On 262,144 fresh monitored trials the example in the table occurred 1,224 times.

[Trial generator](end_records.py) · [Independent interventions and held outcomes](end_path.py) · [Adversarial checks](test_end_history.py) · [Replay](#replay)

## How do the two tags arrive?

In the [delivery experiment](README.md#does-the-electric-history-date-the-free-motion) the lower moves from 0 to 153 and the colour waits at 152. The field and material measurements independently recover the intervals between the four marks. Two [surveys using only home returns](README.md#what-can-two-turns-tell-a-single-receiver) give the same positions and velocities for both tags on the calibrated guide.

## What remains open

This is a finite shared distance between two separately identifiable tags on a prepared Level 2 guide. A single chart unit is fixed by opposite saturated port readings. A physical length standard, a proper lapse and three large spatial directions on Level 202 remain open. On the [Level 202 five-holder release](BIRTH.md) a different comparison preserves a size coordinate on a planar patch. The rank of the slow band alone cannot transfer the present lower bound to that experiment.

## Replay

From the research checkout, use the first command with the mounted release. The other commands use deposited data.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.registration" --mounted
.venv/bin/python -B -m "$m.bodies"
.venv/bin/python -B -m "$m.support"
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.end_counts" --sample | cmp - "$d/end_sample.json"
for f in end_span end_records end_history end_path end_counts
do
  .venv/bin/python -B -m "$m.$f" | cmp - "$d/$f.json"
done
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_end_history.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/EndHistory.lean")
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_bodies"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/Bodies.lean)
```
