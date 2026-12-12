# When can a receiver first tell which direction the sender chose?

**Two observers time four local intervals for a neutral marker to return. One detects the electric signal after two intervals and the other after three.** The same difference recurs at two longer ranges. Their clocks pass calibration. The marker and the field have different rules for crossing the measured contacts.

[Design history](FLIGHT_DESIGN.md) · [Receiver readings and clock clicks](flight.json) · [Replay](flight.py) · [How the signed probe works](DIRECTION.md)

## What is timed

On the Level 202 radius-7,904 camera, station 1557806150 finishes the face 67 circuit at the local release mark. On matched shots the charge goes either way or stays parked. A receiver uses the negative weak stock against the vacancy on its own loop, as in the face 75 sign comparison. Each setting uses fresh copies, with no intermediate path record. At the first appointment where sender reversal changes the receiver's expected sine reading, the receiver can in principle distinguish the choice. The ideal result is derived from exact signed electric changes. Detector sensitivity determines whether that expectation can be resolved.

On separate calibration copies the receiver sends a neutral upper label through vacancies on the shortest enrolled route and immediately back along its reverse, one booked exchange per appointment. The receiver dates both ends of this trip. Each swap produces zero current. The shortest route is selected from the registered contacts, with ties in address order. The code tests two destinations, the charged home and the closest station on the sending loop. Both choose the same receiving station for each loop. The table gives half the measured return interval. This is a range in units of this booked marker protocol.

At each station the [two-gap hand](../../../../openwave/row_02/energy_exchange/observer_route_clocks.py) compares simulated click counts before and after each interval. The calibration at zero and one interval predicts the count of exposures at three. On the field copies the receiving hand advances two pulses per interval and the sender's hand one. This rate difference is removed by their own calibrations. The [clock reader](../../../../openwave/row_29/wave_clock.py) recovers all arrival intervals. The choice of one free update per reference interval and aligned release marks on matched programmes is supplied. A local clock measurement under this schedule establishes neither physical synchronization nor an invariant speed.

| Receiving station | Loop | Home range | Rim range | First ideal sign | First at 0.0001 |
|---|---:|---:|---:|---:|---:|
| 1557806168 | 75 | 4 | 2 | 2 | 2 |
| 1557806169 | 72 | 6 | 4 | 3 | 3 |
| 1557806162 | 69 | 8 | 6 | 4 | 4 |
| 1557806160 | 70 | 10 | 8 | 5 | 6 |
| 1557806850 | 66 | 3 | 2 | 3 | 3 |
| 1557806848 | 7 | 5 | 4 | 4 | 4 |
| 1557804352 | 5 | 7 | 6 | 5 | 6 |

The final column applies an absolute floor to the expected signed mean. It is a sensitivity calculation. No finite sample of receiver signs is claimed for that column. At loop 70 the initial mean is about 0.0000182. At loop 5 it is 0.0000547. Both fall below the floor.

## Why an extra comparison appears

The first two calibrators give time equal to half the home range, or one plus half the rim range. The next two ideal times agree. The other three exceed the home prediction by 1½ and the rim prediction by one. These examples were selected after exploring the chart. They are exact checks of an explanation, not independent statistical validation.

The marker on the shortest path between 67 and 75 takes two steps around face 68. The first magnetic difference at 68 appears on comparison one. The electric update shares that change with the next boundary, so 75 responds on comparison two. Between 67 and 66 the two marker steps instead touch faces 143 and 140. No single active face contains both steps. The signal goes from 67 to 143 to 140 to 66. It takes three comparisons. The first signed means are about +0.01326 and +0.00148, both resolved at the stated floor.

For all seven comparisons the code checks that each nearest rim path on the chosen endpoints is unique. Pair its successive contacts and list the active faces containing each pair. Every pair has a common face on the first four paths. On each of the last three exactly one pair lacks a common face. The actual timing proof uses the shortest chain of adjacent faces, independently computed on the whole camera. The [signed first-front argument](../../../../openwave/row_29/WAVE_RECEIVERS.md) predicts the first nonzero circulation and its amplitude. The Collider reproduces them. This pairing diagnostic is specific to the seven paths.

## Sorting by a later report can change the apparent onset

At each appointment the receiver subtracts the parked displacement. Write v for the source arm overlap, G for the receiver vacuum fringe and r + iφ for twice the overlap of the source displacement with the receiver displacement. In [the calibrated comparison](DIRECTION.md), φ = −3B/18 with B the measured magnetic contrast. The definite launches give opposite sine readings ±G sin φ. The odd and even conditional cosine averages are

    G (cos φ ∓ v cosh r)/(1 ∓ v).

Averaging them with their source probabilities (1 ∓ v)/2 gives G cos φ. Before the first response, φ is exactly zero and that average is the parked value. For the receiver's two pointer axes, the choice of launch sign gives no prior difference. Yet sorting at face 75 by the later odd report changes the predicted cosine by about −0.000000723 at release and −0.0000106 at the first appointment. These values are below the chosen floor. An initial exploratory test expected the release difference to exceed 0.00001 and failed. The signed first response at two is unchanged. The conditional comparison needs the sender's random record and cannot date a message available to the receiver alone.

This excludes a universal conversion of these neutral marker ranges to charged-loop arrival intervals on the tested routes. It leaves the limiting speed of an effective field measured by independently calibrated moving observers open.

Run `python3 -B flight.py` in the [camera environment](QUANTUM.md#joint-simulation-and-verification) with NetworkX. Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The receipt includes the aperture and Collider digests, exact phases, paths, local hand records and the eight-interval sensitivity comparison.
