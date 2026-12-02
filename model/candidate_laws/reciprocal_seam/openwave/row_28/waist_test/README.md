# One central observer ranges three candidate diamond waists

The named Level 202 observer received local-clock echoes at durations 2, 4 and 8 pulses in an added transponder experiment. Comparing transverse closed paths through the responding stations exposes an obstruction to reading those particular durations as proper optical ranges. [Measurements, source identities and clock outcomes](results.json)

## Observation protocol

On each complete Level 1–4 sphere, take observer 0 and the events that supplied its sixteenth productive commit, or its final productive commit if earlier. Each archived recipient records a source identity, sharp value, first version and supplying slot. The reciprocal-enrollment replay reproduced the directly archived entries at every visited owner through the test window. Every transmission used a comparison that actually consumed an earlier local or peer snapshot. We checked each supplier’s copy of each cited sharp value. On the Level 202 slice, replay these inputs within the certified core of the named central observer through version 16. Its complete first receipts through that version match the original journal. The other stations’ supplier entries are reconstructed locally from archived enrollment and load recordings. No spatial coordinates enter the test.

Two operations are added to these recorded histories. A station may annotate a snapshot with a challenge or forward a uniquely identified acknowledgment at its first receipt. These additions cannot trigger or delay repairs. One central material hand receives a calibrated π/6 exposure pulse per productive central commit. In 65,536 fresh matched preparations per quadrature we sampled the hand at every tested commit. Unwrapping its phase recovered every declared pulse ordinal within 0.063 pulse in the five samples. Conditional replies and commit-pulsed clock readings are newly simulated instruments, not original archive entries. Identifying the added pulse convention with physical proper time is a further premise. [Clock calibration](../../../v3/CLOCKS.md)

At its initial commit the central observer issues a challenge. In separate matched trials it asks for an immediate acknowledgment through i and home, or through i, j and home. It reads the return on its own clock. This construction needs no clock synchronization across the three stations. All pairs of reflectors whose direct return landed at the selected duration are tested. A route that does not return before the upper tip is censored. Versions are local event ordinals, and propagation follows the actual prior snapshots that supplied each productive update.

| Carrier | Reflectors returning at 2, 4, 8 pulses | Pairs with both transverse orders returned at each duration | Outcome |
|---|---|---|---|
| Complete Level 1 | 3, 3, 8 | 1/3, 3/3, 8/28 | Two distinguishable antipodes at duration 4 |
| Complete Level 2 | 3, 3, 6 | 1/3, 3/3, 15/15 | At duration 2 one closed path returns at 5 and its reverse at 4 |
| Complete Level 3 | 3, 4, 6 | 3/3, 3/6, 15/15 | Three mutually antipodal directions at duration 2 |
| Complete Level 4 | 3, 3, 4 | 1/3, 3/3, 6/6 | At duration 2 one closed path returns at 5 and its reverse at 4 |
| Certified Level 202 window | 3, 5, 5 | 3/3, 10/10, 10/10 | Two distinguishable antipodes at all three durations; 6 versus 8 on reversal at duration 4 |

## The transverse optical test

On the static de Sitter branch suppose all beacons are stationary and every reflection prompt. Give light speed the value one in central clock units. An out-and-back time T gives optical radial range s = T/2. For an equal-range pair i,j the measured three-leg time L gives optical separation d = L − T. Reversing the closed trip must yield the same L. The static optical metric is hyperbolic three-space, with optical radial coordinate s = R artanh(r/R) at areal radius r. Unique geodesics then imply that d = 2s requires opposite directions. There is exactly one antipode at this radius. The same conclusion holds in the flat limit. [Static-patch metric](https://arxiv.org/abs/1109.4942) · [OPH round-diamond theorem](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L430)

At duration 8 on Level 202, both station pairs i,j and i,k give L = 16 in both orders. Both would place the second station at the unique antipode of i. But the independent closed trip through j,k gave L = 12 in both orders. Its inferred separation is 4. That excludes the exact raw pulse metric on every positive finite static curvature radius. This antipode test alone has no curvature-independent finite-error margin. For example, s = 4 and R = 0.5 allow the three separations 8, 7.999832 and 4. Taking j opposite i and setting the j,k angle to 2 arcsin[sinh(2/R)/sinh(4/R)] produces those distances.

There is a separate curvature-independent margin. On the duration-4 shell one closed trip gives 6 pulses and the reverse gives 8. Both can agree with one reciprocal time only if the common per-duration allowance is at least one pulse. For the simulated pulse hand, simultaneous 99% Hoeffding bounds over at most 170 quadrature frequencies give an absolute click-probability error of 0.008923 per bin. With the calibrated quadrature swing 1/(4√3) this is an angular error of at most arcsin(√2 × 0.008923 × 4√3) per timestamp. The resulting error of a difference between two central readings is below 0.243 pulse, conditional on the independent tick-meter preparations and its registered frequency. Arbitrary waiting delays, an unknown mapping between semantic commits and proper time, or finite-service asymmetry can change the physical interpretation. This test concerns prompt delivery on the declared ruler. It leaves coarse-grained light propagation open.

## Sensitivity control and the horizon

Four equal-radius reflectors with tetrahedral directions in a supplied static de Sitter geometry furnish direct and transverse time readings on a central clock. With a known control curvature radius of 2.5, radial returns are 2, 4 and 8 and the three-leg transverse returns are 3.646946, 7.365684 and 15.081563. Inverting the first transverse reading recovers 2.5 and predicts the other two without refitting. In the flat tetrahedral control the latter two would be 7.265986 and 14.531973. These are control geometry results. Their proper waist areas are not measurements on v3.

The central v3 receiver obtains three clocked response sets with the declared instrument. The transverse controls prevent assigning those response sets a static proper waist area by this ruler. Measuring the areas independently, or identifying an effective optical signal that passes the range and reversibility checks, would supply the missing premise for the OPH horizon inference. [Two-duration horizon-area inference](../horizon_readout.md)

## Predicting a withheld route on Level 202

Observer 0 timed 23 pairs of reflectors on the three registered echo shells. For each pair we used the tour through the lower-address station first to predict the reverse tour. A stationary reciprocal optical path with prompt replies predicts the same elapsed time in both directions. The intervals overlap for 22 pairs. At offsets 1597151115 and 1597151117, the first order took 5.964 pulses (joint 99% interval 5.859–6.065) and the reverse took 7.977 (7.855–8.093). [Observer clock and held-out results](heldout-geometry.json)

We also withheld a complete transverse edge. Three stationary landmarks in Euclidean optical geometry have position vectors $x_i$ relative to observer 0. Their three squared pair distances sum to $3\sum_i |x_i|^2-|\sum_i x_i|^2$. Direct returns bound the radii, and two measured tours bound two of those distances from below. The identity then bounds the third distance from above before its tour is read. The implementation also uses the parallelogram identity when it gives a tighter bound. Every triple and each of its three possible withheld pairs was tested. Six of 63 held tours exceeded the bound. The six come from two triples, with each of their edges held out once. For the four-pulse shell, the upper prediction was **7.028 pulses** and the observed lower bound was **7.855**. All twelve held edges and six reversed tours on the known stationary Euclidean control passed. [Test and control](heldout_geometry.py) · [Predictions and central readings](heldout-geometry.json)

The joint 99% intervals cover all 34 cosine and sine click probabilities on the 17 central timestamps by Bonferroni-corrected exact binomial intervals. Angular bounds use the corners of each quadrature rectangle and verify the unwrapped phase branch. Several routes share a timestamp. These comparisons test the prompt geometric interpretation of the tagged service on its instrumented clock. Native proper-time calibration, independently identified null arrivals, and a manifold embedding require separate observations.

## Replay

From the RER checkout with the research overlay, NumPy and SciPy, run the following command. The complete small-sphere source archives, public central journal and four Level 202 material files are authenticated against their registered digests. [Public run register](https://floatingpragma.ai/experiments/lss202-data.html#reciprocal-seam-v3)

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.waist_test.measure /path/to/level202/material --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.waist_test.heldout_geometry /path/to/level202/material --verify
~~~
