# What geometry do these observers agree on?

Two Level 202 observers can each describe their early records with the same pair of stationary stations and uniformly spaced clock ticks. When they exchange their complete histories, three comparisons disagree with that description. Four later observers can each verify the obstruction from records all four share. Changing the assigned tick intervals supplies a stationary chart that fits every comparison on the two writers’ combined records. [Native comparison](shared-order.json) · [Both electric cuts and enrolled material](material-neighbours.json)

## Which records are shared?

An event is identified by its writer and local journal version. One reading follows the previous home record and the deliveries credited with at least one newly received origin. A second follows the same home record and every enrolled neighbour actually consulted to produce that version. A consultation can deliver information the receiver already holds. For each reading, the comparison follows all predecessors recursively, including paths through other writers.

A history containing an event certifies its whole recorded past on that reading. The reconstruction checks equality of the complete parent sets for common events and equality of each local past before and after the merge. All direct links increase the writer-version index by one on these apertures. This certifies a finite acyclic order. Index differences give no elapsed duration without a clock calibration. The observer can certify the absence of *credited ancestry* from the complete credited past. A physical signal can have a different record, as the [disputed-slot intervention](../../../row_21/signal_order/JOURNAL.md) shows.

| Tips and causal reading | Local history sizes | Common events | Common direct edges | Union events | Union direct edges | Strictly ordered pairs in union |
|---|---|---:|---:|---:|---:|---:|
| A, B at local version 5 · credited | 94, 71 | 65 | 127 | 100 | 217 | 991 |
| A, B at local version 5 · all consultations | 96, 71 | 67 | 135 | 100 | 219 | 1,000 |
| Observer 0 and three neighbours at local version 8 · credited | 271, 289, 239, 307 | 185 | 441 | 379 | 976 | 10,131 |
| Same four tips · all consultations | 271, 290, 239, 307 | 185 | 443 | 380 | 983 | 10,175 |

A is owner 1597151115 and B is 1597151117. The four later reporters in table order are observer 0 (1597151118), 1597151106, 1597151119 and 1597151113. The intersection contains what each reporter already has. The union is the account they can build from all their complete pasts. An ordered pair in the union occurs together in some history because the observer who has its later event also has its past. When no view contains both members of a pair, completeness therefore certifies their incomparability in the union. The credited two-tip merge supplies 174 such comparisons across all writers. The four-tip merge supplies 5,125. [Finite restriction, uniqueness and acyclicity theorem](GluedOrder.lean)

## A four-comparison test of affine clocks

Restrict attention to the events written by A or B at versions 0 through 5, preserving ancestry through all writers. A’s credited past contains eight of these events and B’s contains ten. They share six. Assigning time twice the local version at each station and a constant flight time of three reproduces every pair that either observer can test separately. They use identical coordinates on their overlap. Combining their records supplies eight additional pairs and makes all 66 pairs decidable. Three of the new comparisons disagree with that chart.

Four comparisons exclude every choice of independent positive affine clock gains, origins and constant directional flight times. Write A’s chart times as $u+ai$ and B’s as $v+bj$. An event at one station precedes an event at the other exactly when their time difference reaches the directional flight threshold.

| Source and receiver | Credited ancestry | Consequence |
|---|---|---|
| B1 → A3 and B2 → A5 | First present, second absent | The first flight time difference exceeds the second, hence $b>2a$. |
| A0 → B2 and A4 → B5 | First present, second absent | The first flight time difference exceeds the second, hence $3b<4a$. |

Both inequalities cannot hold for positive $a$. Distinct thresholds in the two directions cancel within each comparison. All seven named events lie in the *intersection* of the later four credited histories. Four explicit stationary affine controls each satisfy three of the four signed comparisons and violate the remaining one. This establishes irredundancy for this witness. [Lean proof](AffineStations.lean) · [Signed controls and all mismatches](shared-order.json)

Two controls bound the physical interpretation.

* For all 66 credited pairs, a stationary one-dimensional chart with separation 9 fits exactly if A’s six chart times are 3, 7, 11, 15, 19, 21 and B’s are 0, 4, 14, 18, 22, 26. This demonstrates existence of a chart and leaves calibration to an actual elapsed-time measurement.
* Under the all-consultations reading, B2 precedes A5. Of the four directed comparisons this alone changes. Both local histories and their 66 merged A/B pairs then fit two units per version with a constant flight time of three. The two causal readings answer distinguishable questions on the same material.

An obstruction on these 12 events also excludes the same affine stationary interpretation of A and B within any larger credited history that faithfully includes them. The positive irregular-time chart was tested on the 12 events. For the later 379-event union a distinct common placement is given below.

## Dimension, observers and clocks

In observer 0’s separate 19-event version-four diamond, an antichain witness rules out a flat one-spatial-dimensional chart. Planar and nonplanar coordinates each reproduce all 81 ordered and 90 incomparable pairs. For the nonplanar chart, two time-oriented boosts reverse the coordinate-time order of one spacelike pair, from +225/4 to −225/4. They preserve all 171 interval signs and every causal direction. The boosts are coordinate transformations of this chart. They assign no measured native speeds to the reporting observers. A separate 30-event union already has both planar and nonplanar placements. [19-event dimension witness](../../../../observer_tests/causality/ORDER.md) · [Exact frame control](frames.json) · [30-event union](../../../row_26/causal_stationarity/SHARED_BIRTH_DIAMOND.md)

The [smooth chamber construction](embedding/README.md) realizes all 71,631 pairs of the later union in a single globally hyperbolic spacetime with compact spatial sections. Both two and three spatial dimensions work. A [second construction](einstein_domain/README.md) embeds the same records in a smooth open domain obeying the vacuum Einstein equations. Restoring paths through its surrounding space adds at least 29,465 causal comparisons. Different tidal curvatures give the same finite order and distinct two-clock and free-passage predictions. The [four local clock hands](calibration/README.md) supply an independent comparison on these same reporters.

Order gluing determines the unique relation on the identified, covered events among accounts that preserve each past-complete local record. A faithful 3+1 cone on the explicit region nets has its own theorem. To apply the source-net continuum result to this union, one must identify physical signal dependencies and calibrate local flights, clocks and counts on the same records, then supply the spatial and refinement hypotheses. Neither a unique spacetime metric nor the spatial expansion of freely ranged stations follows from the uniqueness of this glued relation. [Faithful region-net cones](../../../../../../../Lean/Geometry/CausalOrderComposition.lean) · [Calibrated primitive record identification](../../../../../../../Lean/Geometry/SourceRecordGluing.lean) · [Source-net refinement](../../../../../../../paper/tex_fragments/SOURCE_NET_CAUSAL_LIMIT.tex) · [Free-station ranging control](../consensus_range.md)

## Reproduction

Run from the research repository root. The first command reconstructs the deposited 110-row material aperture and compares every credited parent with the separately deposited native order. Passing the observations directory also resamples the same material from each registered Level 202 cut and verifies each release manifest. The second command reads the separate 19-event order and chart.

```sh
module=model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.shared_order
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$module.measure"
python -B -m "$module.frames"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$module.measure" --archive "$archive"
cd Lean
proof=../model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/shared_order
lake env lean -j 1 "$proof/GluedOrder.lean"
lake env lean -j 1 "$proof/AffineStations.lean"
```
