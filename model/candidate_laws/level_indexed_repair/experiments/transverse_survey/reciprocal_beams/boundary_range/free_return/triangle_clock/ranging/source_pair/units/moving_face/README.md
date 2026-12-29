# How large can the face be if its observers move?

Observer 47 receives a payment at credit 1853, sends the work through 26, and receives it back at 1854. The same free unit visits 13 and 51 in between. **A size bound survives when both of those observers move.** On the bounded Level 202 opening 1503/11, suppose 47 is inertial in a flat local reconstruction and the entropy comparison applies to the triangle halfway through this particular gap on 47's clock. With the six-reading area assignment and Einstein normalization, the gap must last **at least 11.8584 Planck times**. The earlier bound of 19.1140 used a stationary triangle. An independent duration shorter than the new threshold would test the area assignment even with two moving landmarks. [Ten bilateral tickets and two alternative histories](read.py) · [Source and seven paired cancellations](../README.md)

## What the clock bounds

Consider the inertial frame in which 47's two endpoint events occupy the same spatial position. Call their coordinate time separation D. If 47 accelerates, converting its recorded proper duration to D requires information about its motion. A face is the Euclidean triangle joining the three observers at an agreed time in this reconstruction. The signal and the three observers must all have speeds at most c on the relevant intervals.

If the travelling unit meets a landmark at time t after departure, the landmark at that meeting is within both ct and c(D−t) of the endpoint position. The outbound and the remaining journey certify these two bounds. By the midpoint, that same landmark can be at most another c|t−D/2| away. The sum is at most **R = cD/2**. This applies to each encountered landmark separately, at any order of visits. Observer 47 itself is within the midpoint ball because it is present at both endpoint events. The initial receipt at 47 precedes its departure, so the receipt-to-receipt budget also covers that wait.

| Face being compared with the entropy reading | Bound on its area A | Minimum D in Planck times |
| --- | --- | ---: |
| Midpoint, all three observers may move | A ≤ 3√3 (cD)²/16 | 7.3570 |
| Midpoint, 47 remains at rest | A ≤ (cD)²/8 | 11.8584 |
| At 47’s return, 47 remains at rest | A ≤ (cD)²/2 | 5.9292 |

For the first row the three midpoint positions fit in a ball of radius R. The sum of the three squared sides is at most 9R²: subtract the squared length of the sum of the three position vectors from three times the sum of their squared lengths. For any Euclidean triangle that side sum is at least 4√3 A, by the squared-side area identity. When 47 stays at the centre, the two sides from it are at most R, giving A ≤ R²/2. At the return epoch, the outbound travel to a sighting plus possible landmark motion up to the return gives radius at most cD. [Finite inequalities](MovingFace.lean)

The numerical thresholds use **ηA ≥ 4 ln 3**, η = 1/(4ℓₚ²), and c equal to the vacuum light speed. They are rounded down. The inequality for A requires the common-face assignment across preparations, the physical fixed-proper-volume entropy laws, and an area reader determined by the six measured responses. For moving observers the epoch of that assigned area is an essential premise. The interval is one local receipt credit. Which physical duration it represents remains measurable. These results hold on the stated flat comparison and leave the curved case open.

## A signal that distinguishes the two shapes

Two explicit reconstructions give every transfer the same emission and reception positions, dates and direct travel at c. They even give each participating observer the same proper durations between all recorded events of the excursion. In illustrative units with c = 1, 47 is at rest and the round trip takes 133/4. During a gap between reception and forwarding at 15, observers 13 and 51 move sideways, rest for 16 units, then return to their earlier positions. Their speeds and local elapsed times agree across the two reconstructions. Changing which way 51 moves changes the midpoint area.

| Midpoint reading in the two reconstructions | Same direction | Opposite directions |
| --- | ---: | ---: |
| Face area in the chosen length units squared | 3/2 | 9/2 |
| Distance from 13 to 51 | 1 | √37 |
| Duration on 13’s clock for a new direct prompt echo to 51 and back during the rest | 2 | 2√37 |

The listed echo is a held prediction for an additional instrument. Both possible round trips fit within the rest interval. The chart units, trajectories and prompt light calibration are supplied for this control. The source measurements and the identical paid histories alone do not tell 13 which echo it would receive. An independent comparison on the face at the relevant epoch could distinguish these accounts. Run `python3 -ISB read.py` to match the archived grant and verify the geometries with rational arithmetic. [Comparison design](PLAN.md)
