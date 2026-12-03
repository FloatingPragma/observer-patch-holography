# Can two receivers predict a held receiver's tagged echoes?

On both Level 13 circuits, two receivers' records predict a third receiver's echo delay and gateway head at the same observation epoch. This works from the route survey alone. A later-epoch forecast based on constant motion fares worse, and the recorded echoes cannot distinguish the same guide drawn flat from a folded guide that changes the tag's spatial direction. The experiment therefore does not establish a velocity or rest frame in the effective bulk. [Raw echo records and forecasts](held-view-motion.json) · [Replay](held_view_motion.py)

## Fit from A and B, test at C

Reuse the [released weak pair](RELEASED_PAIR_ECHO.md), the two opposite phase preparations, the pinned control and the fixed side seam held open. Choose the two training receivers A and B and held receiver C by their positions on the surveyed cycle, before drawing target data. Their offsets are 1002002, 1002014, 1002009 on the 18-port circuit and 1014048, 1014240, 1014243 on the 30-port circuit. Both circuits share one Level 13 archive footprint. Each acquisition is a fresh replay on the archived wiring. A known isolated pair tags the echoes, using the supplied detector rather than a native reflection channel.

The same early pulse at A precedes the final query on the main acquisition. Keep joint records including all early outcomes and misses. Also acquire late-only controls omitting the early pulse, and report a separate comparison conditional on the early one-hop positive record. That conditional comparison is not used to replace the all-starts test. A and B differ in which heads and delays correspond to the same survey aperture. Their fixed-mount calibration, not a position read from the target state, supplies the correspondence to C. Pool the counts through that correspondence and predict C's entire joint delay-and-head distribution, including misses. Only then acquire C's target records.

Run two versions of the final query. In the swept query all pulses are sent at the same booked tick, and different stations are interrogated at different times along the flight. As a timing control, send separately addressed pulses at different ticks so they sample the apertures at a common reflection time. This latter case makes transfer a test of calibrated receiver relabelling. It does not add an independent spatial measurement. Both versions use the same model for the echo interaction and a supplied clock. Neither derives proper time.

For a harder prediction, withhold both C and tick 156. From ticks 12, 60 and 108 estimate a constant drift by fitting the phase of the first circular moment of the arrival profile. Translate the tick-108 profile by that fitted drift, retaining the measured hit fraction and shape. Predict C at tick 156 with the same route calibration. The persistence control does not shift the profile at all. Neither forecast uses the generating Hamiltonian, the simulated target coordinates or the held target observations.

## What transferred and what did not

Errors below are total variation between the predicted and observed distributions. For example, 7% total variation is the maximum difference in predicted versus measured probability of a set of the possible receipts. The comparison uses all starts, including misses, with 4,194,304 starts per acquisition. Each pair of entries lists the 18- and 30-port results.

| Final query | Largest error at held C, matched epoch, moving preparations | Forward at held C and tick 156, drift vs persistence | Reverse at held C and tick 156, drift vs persistence |
|---|---:|---:|---:|
| Swept | 0.46% / 0.40% | 6.93% vs 10.25% / 7.57% vs 10.47% | 11.08% vs 10.67% / 11.18% vs 10.78% |
| Common reflection time | 0.051% / 0.047% | 6.81% vs 10.23% / 7.28% vs 10.24% | 10.95% vs 10.66% / 10.97% vs 10.68% |

On the 30-port forward swept trial at the later tick, the drift predicts a most frequent successful echo of **8 round-trip ticks on the + head**. C instead most frequently records **10 ticks with both heads tied**. That misses the held observation despite getting the drift sign. For the pinned preparations, every all-starts future drift prediction is within 0.036% of the held distribution. The late-only and early-positive results are in the raw records. The constant-shape trajectory is not a reliable future predictor on both moving preparations. This does not exclude a different evolution rule on the same network.

## Why there is no 3D direction in these receipts

There are two independent checks.

1. **The calibrated flight times cannot all be straight-line ranges.** Let A be the origin and D the antipode in the calibrated cycle. The left and right neighbouring stations L and R are each 1 half-round-trip tick from A. Each sits on a shortest route to D. The two routes give $d(A,D)=d(A,L)+d(L,D)=d(A,R)+d(R,D)$, with $d(A,D)=3$ or $5$. If those exact distances were straight-line Euclidean distances up to one common factor, both triangle equalities put L and R at the same point on segment AD. The recorded $d(L,R)$ is 2, not 0. This rules out that radar interpretation in any static flat spatial dimension, not a bulk model in which rays are routed or have independently calibrated delays.
2. **Routing measurements are exactly indifferent to a fold.** Embed the cycle as a planar unit-edge polygon. Rotate the arc containing the first detected aperture by 30° about the chord joining the origin and antipode. The unit edge lengths, port labels, detectors and clock schedules used by the instrument all stay the same. C and its two survey heads do not move. But the elevation of the first aperture in C's frame changes from 0° to a magnitude of **12.84° or 10.78°**. This changes a proposed physical bearing, but not any echo outcome or its probability. The argument applies to the moving and pinned trials alike and does not depend on sample size.

The remaining discriminant is a **target-sensitive bearing component normal to two independently surveyed directions at C**, acquired on the same tag and not inferred from the receiving slot. An error below half the smaller separation, about 5.4°, would distinguish these two placements if the references are themselves calibrated. Test that this component follows the tag when routing changes and does not follow the route when the tag is held. Only then can a cross-view trajectory test constrain bulk velocity, a co-moving frame and subsequent rest-energy comparisons. [Independent Level 202 bearing audit](../../spacetime/THREE_VIEW_RANGE.md)

From the RER checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.held_view_motion --verify
~~~
