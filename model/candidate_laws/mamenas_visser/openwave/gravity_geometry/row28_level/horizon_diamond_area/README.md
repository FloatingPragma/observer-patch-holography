# Can the tagged diamonds be ranged on the center's archived preparation?

Two independent simulated return-clock banks give a finite triangle-inequality violation on the level-202 center at **every one of the 2,000 measured cuts**. The cuts bracket the gateway pass on all 1,000 archived sweeps. Even the weakest of the finite triangle witnesses requires more than **12.045%** common relative tolerance on the sides. Using the fastest local sequences of those same contacts as the distances forces at least one collapsed face on every cut. The independent ordinary-axis control passes the same ranging comparison. These results exclude a transfer of this return-time ruler to a nondegenerate center-shell triangulation at the tested resolution. [Full receipt](result.json) · [Replay and two clock banks](check.py) · [Finite implications](Ruler.lean)

## The tagged clock cuts

The tagged transport experiment enrolls the antipodal gateway peers of center ports 3 and 1, with address offsets \(+1\) and \(-5\) from the archived center. It launches on sweep 130 and receives on sweeps 135 and 140, at elapsed center readings of 19.24733617 and 38.49467234 reference visits. The center material stays identical in the echo and withheld-reply arms, including their clock and polarization readouts. The peer re-prepares its own endpoint stock for the controlled reply. The center ranges below apply to the matched center stocks. Geometry at the peer after the reply requires a separate range measurement on that preparation. The matched-request control changes the center stock and has its own clock. [Tagged transport method](../horizon_diamond_transport/README.md) · [Clock and tagged records](../horizon_diamond_transport/result.json)

The paired commitment cuts are immediately before the gateway passes at sweeps 133 and 135. The short interval's chosen event is 1.24135 visits past halfway. The longer interval's event is exactly halfway on that clock. These are timed commitment events. The location of a geometric maximal section requires an independent reconstruction.

On independent copies of the center stocks at the matching cuts, the return meter gives the following intervals. The long-side column is a lower bound. The two-leg column is the upper bound on the sum of the other measured sides in that face. Distances use the independently calibrated ruler clock's half-rate tick. The elapsed figures identify its preparations on the center clock in reference visits. The two meters retain their own units.

| Center cut | Reference visits | Finite inconsistent faces of 20 | Witness face | Long side | Other two sides | Forced collapsed faces using local routes |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| Before gateway sweep 132 | 479.290803058 | 10 | (3,8,9) | ≥ 41.47920 | ≤ 2.79704 | 5 |
| Before gateway sweep 133 | 483.156828461 | 12 | (0,1,5) | ≥ 22.67758 | ≤ 2.76086 | 7 |
| Before gateway sweep 135 | 491.539148007 | 10 | (4,5,11) | ≥ 14.24963 | ≤ 2.05805 | 6 |

The two tagged peers are four gateways apart on the shortest registered route that avoids the center. Its address offsets are \(1,-1,-4,-3,-5\). Each gateway pass can relay a dependency at most one hop. A transverse return on such a route needs at least eight passes, beyond the five-sweep short interval. The path count gives a schedule bound. Independently timed transverse signal propagation and return along the route require their own records. An echo through the center supplies two center-relative readings. A proper-area measurement also needs separations across the section. [Route and paired port labels](result.json) · [LSS202 schedule and dependency bound](../../../../../../experiments/mamenas_visser_formation/LSS202.md#parallel-execution)

## Instrument, controls and finite inference

The replay checks the center export and protocol hashes, reconstructs the logged center stocks from the recorded sign banks and registered draws, and matches both stations' detector words at each sweep. The auxiliary meter uses independent copies of the recovered stocks on each of the 30 center seams. For a negative-mark probability \(p\), a native common turn preserves the two-stock overlap. The half-return mean is \(1/(2p)\) in the calibrated half-rate clock. Each bank independently simulates \(2^{20}\) two-mark round trips per responding link through the negative-binomial distribution of accumulated failed ticks. A link with zero return rate enters the zero-mark bank with \(2^{20}\) comparison opportunities and an upper bound on its rate. The two bank intervals give 99% simultaneous coverage over all test and control links by a union bound. In the ordinary-axis control the known overlap gives \(p=2/5\). The 30 exact reference means of 1.25 ticks lie within the corresponding intervals, which together bound the total of the 20 Euclidean triangle areas in [13.34873, 13.72235] square auxiliary ticks. These banks measure the return-time law on simulated matched stock copies. [Calibrated return ruler](../../row26_stationarity/refined_geometry/README.md#reconstructing-an-enclosed-volume) · [Archived clock and replay](../../../../../../experiments/mamenas_visser_formation/LSS202.md)

If a measured long side has lower bound \(M\) and the other sides have upper sum \(S\), a common relative tolerance \(\epsilon\) for assigning the sides to metric distances requires \((1-\epsilon)M\le (1+\epsilon)S\). This gives \(\epsilon\ge(M-S)/(M+S)\) and is unchanged by any common length scale. The largest lower bound per cut, minimized over the measured cuts, is 0.120897 before and 0.120450 after the gateway pass. For local route distances the checker bounds the shortest feasible path through a nominated vertex by the sum of upper distances to and from it. It bounds every path avoiding that vertex from below. Each strict separation forces equality in the triangle inequality for that face's routed distances.

An independent argument preserves at least one forced equality at 831 cuts per phase even when extra routes obey the same paid-contact lower bound. Two contacts between opposite sectors each take exactly one tick. A same-sector contact opposite them has lower bound greater than two ticks. Every additional path between those endpoints has at least two contacts and each contact pays at least one tick, so the two-contact path attains the shortest possible distance. Such side lengths give zero area under the local triangulation. These statements concern the side-length assignment under the calibrated return-time instrument. A different transverse ruler or a side assignment based on additional calibrated records has its own hypotheses. [Tolerance and shortest two-contact proof](Ruler.lean)

For the proposed static-patch inference, \(A_1\) and \(A_2\) denote the proper areas of the widest sections of the two causal diamonds. The available clock comparison locates the tagged events, and the two return-time assignments fail their local area calibration. The archived experiments therefore supply neither \(A_1\) nor \(A_2\). The first unmatched geometric premise is transverse distances measured on the same causal-event cohort with a calibrated ruler that passes the local side checks. [Two-duration geometric implication](../horizon_readback/README.md#from-causal-sets-to-the-centers-diamond)

## Reproduce

Run from the RER root with the formation archive's registered protocol and the 1,000-sweep center export. Both simulation banks and the source validation run without a network request.

~~~sh
archive=model/candidate_laws/mamenas_visser/openwave/submission_readiness/new_material/archive_data
protocol='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
.venv/bin/python -B -W error -m \
  model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.horizon_diamond_area.check \
  "$archive" "$protocol"
(cd Lean && lake env lean ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/horizon_diamond_area/Ruler.lean)
~~~
