# What a finite counter changes

**Eight more fully settled spheres.** In each history the two receivers agree on the active reports. All eight rate histories favour a local clock pattern over the proposed restriction to a dipole and a spatial constant. The new pattern is detectable. The extra optical frequency selected on the smaller spheres predicts poorly on the larger ones. Free gravitational motion, physical expansion and the particle spectrum remain open.

[Rule and decoder](counter.py) · [Plan](COUNTER_PLAN.md) · [All scores](counter.json) · [Replays](records/) · [Finite bounds](COUNTER_BOUND.md) · [Checks](test_counter.py)

## 1 · One counter per corner

Use the [same exposure in each coherent stroke and hand](RESERVE.md). Change only the memory of the share. A corner raises its counter by one when its rate exceeds or equals two meter errors in magnitude. Otherwise it lowers the count by one. Keep at least the largest *previous* neighbouring count minus one. Clip to the range 0 through M. The next share is 1−q/(2M). Initially q is zero. M is the smallest positive integer for which one decrement in share is no larger than hm, the existing dimensionless pin step. No angle, particle mass or cosmological constant is used for event selection.

On the 80-home spheres, M = 5 requires three bits. On the 320-home spheres, M = 9 requires four. These count the additional **classical counter**. The [quantum cutoff](MEMORY.md) is separate and covers only the stated binned experiment. For deterministic per-corner controllers with no clock, other mutable storage or access to earlier journals, required to give the exact uniform responses, M+1 distinct internal values are necessary. Starting uniformly and giving consecutive busy inputs reaches all M+1 different output shares. Two different required present outputs cannot use the same memory value. This argument concerns one prescribed input-output rule. It makes no optimality claim among OPH laws.

[The estimate](COUNTER_BOUND.md) proves positive quadratic energy and stable evolution at each frozen exposure for every level on this chart. Unlike Reserve, the counter can reach half exposure within one optical radius rounded up and recover on quiet reports. This demonstrates an available response. It does not prove that ordinary records sustain macroscopic spatial variation. The three-write example in the bound refutes uniform stability over arbitrary switches. On the 20-home chart the even, nonconstant sector gives the instability. Using the highest, odd sector for the same check gives a stable product instead.

## 2a · Same measurements on different bookings

The four L1 and four L2 trials contain 290 active writes per source summed across trials, 207 strict repairs, no launches. Homes 0 and 79 or 0 and 319 receive and verify every trial. With all previous rates and the recorded load path, predict the next rates by Gaussian integration. Share decisions use earlier reports only. Measure the X and Y hand signs at the same actual resets. [The comparison rules](ACTION.md) and [continuous-memory predecessor](RESERVE.md) describe each detector. For compatibility the JSON key `reserve` refers to the full proposed share in each report. In counter.json it always uses the integer recurrence. Each fit is on one history, with no subtraction of a paired experiment. The low-mode forecast uses all previous local rates for the clock conversion.

| Competing prediction on the second halves | Counter minus rival rate log score in nats | Rival hand Brier loss |
|---|---:|---:|
| Same counter | 0 | 0.127391 |
| Fixed exposure | 164,218.31 | 0.2498 |
| Antipodal shares | 269.86 | 0.1300 |
| Spatial mean each write | 121.31 | 0.1287 |
| Mean and dipole | 116.47 | 0.128234 |
| Same shares without the curvature term | 10.21 | 0.127391 |

The comparisons include 2,907 later hand signs. Each number is a realized score. Omitting curvature affects the coherent kick, and the hand has the same predictor on the same prior readings. Seven of eight trials prefer the specified curvature term on the rate comparison. Omitting it gains 0.003 nats on one. On L2 the proportion of saturated corners in the later windows ranged from 44.8% to 82.8%. No law-to-law difference is estimated by subtracting scores across disjoint bookings.

**A rejected mass interpretation.** Repeat the [round scalar test](SPECTRUM.md) using these trial clocks. The full model gains 4.48 nats on L1 and 1.75 on L2 over the nine-component round forecast, compared with gains of 166.91 and 819.82 over frozen propagation. In the four-component mass search the best extra frequency on L1 is 0.525 per unit optical evolution. It gains only 0.80 nats over zero there and beats 0.500 by just 0.000174 nats. With no refit it **loses 54.28 nats** against zero on L2. All four L2 spheres prefer zero to 0.525. The 138-write history contributes 45.95 nats of the loss. The L2 losses for 0.025 and 0.05 are only 0.064 and 0.290 nats. Small gaps remain viable. This comparison rejects carrying that apparent common gap across sizes under this detector. It gives no exclusion of a different excitation or interacting field.

## 2b · How far does this get?

The curvature term is part of the proposed generator. A positive score against its deletion shows that the instrument can resolve it. A spatially responsive controller on a fixed screen predicts the same records. The [geometric test](LIFT.md) explains the much narrower inference available from the dipole comparison and a contradiction for one global proper-clock interpretation. A receiver has yet to recover a physical transverse area or a calibrated free trajectory from this instrument. No gravitational or particle identity follows from the score.

For a full replay run `python3 -B -m model.candidate_laws.unison_dwell.counter model/candidate_laws/unison_dwell/records` from the repository root. Use a fresh folder and add `--generate` for new settlements. The shared [verification command](README.md#replay) checks all six experimental arms.
