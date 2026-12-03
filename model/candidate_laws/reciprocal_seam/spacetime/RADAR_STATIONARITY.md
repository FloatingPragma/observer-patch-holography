# Echo range, stationarity and relativistic motion

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

[The held geometry and recoil follow-up](DISTANCE_RECOIL.md) tests whether first-arrival ranges can serve as a common flat ruler and fits the guide's rest energy and speed without supplying either.

The stationary material pair now has an active two-way echo at three surveyed receivers. Correcting the recorded reply delay recovers the same network distance at repeated acquisitions. In a separately calibrated benchmark, two independently logged observer clocks can distinguish a target at rest in one frame and moving in another. The native range and relativistic velocity premises require further attachment. [Open-link material pair](../particles/standard_model/STATIONARY_PAIR.md) · Two-way raw receipts (recorded LDC path `docs/LSS/data/birth-radar.json`)

The [Level 13 released-pair follow-up](../particles/standard_model/RELEASED_PAIR_ECHO.md) obtains two material-gated returns in one replay. It resolves range change and a coarse arrival direction on a supplied clock, and quantifies disturbance by the first pulse. The native ruler and proper-time identifications remain separate.

## An active reply from the quiet material pair

Use Level 202 formation 4293383343 and the successful compact-pair preparation. It has one weak stock on each forming cell at all sampled exposures 0, 1 and 2. The source at 1,431,127,786 gates its reply on **its local material detection**. We use the terminal stock counts to replay that gate. The original weak stock preparation is preserved in the material sector. The optical receiver and the link between its port detection and the local stock receipt are supplied instruments.

Each outbound signal uses the archived reciprocal wiring of the optical walk. At its first absorption by the target, an occupied latch issues a new pulse after an independently logged delay of 0, 3 or 7 ticks. The receiving observer records the return on its optical clock. The forward and return legs are separate first-hit measurements. Other returning paths can arrive later or be absorbed. A blank material gate never responds at the same mounting. It gives three null controls of 1,048,576 trials each. The optical crawl is a finite graph walk with one reciprocal gateway per tick as its causal bound. [Optical walk and detector implementation](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/src/instruments.rs) · Linked first-hit replay (recorded LDC path `tools/birth-radar.mjs`)

| Recorded turnaround | First return at 1 and 2 gateways | Predicted first return at held 4 gateways | Measured first return | Predicted median from near/middle | Measured median |
|---|---:|---:|---:|---:|---:|
| 0 ticks | 2, 4 | 8 | 8 | 35 | 18 |
| 3 ticks | 5, 7 | 11 | 11 | 38 | 21 |
| 7 ticks | 9, 11 | 15 | 15 | 42 | 25 |

At the first arrival, removing the logged latency gives one gateway per optical tick on each leg. This fixes an **operational network distance** from a named receiver to the tagged source. The mean or median arrival can depend on path weights and reflections. In this experiment the median fit on the two short paths fails the held fourth-gateway measurement. The tests don't measure sky angle, and the optical drive clock is not identified with the observer's proper time.

## What a relativistic rest test asks observers to record

For a prompt echo of a unique tag, an inertial observer uses its own launch $t_-$ and return $t_+$ to assign the reflection event radar time $T=(t_++t_-)/2$ and range $r=c(t_+-t_-)/2$. A known stationary calibration target can report and remove a finite turnaround delay. The moving tests use prompt returns. The rule for a delayed moving reflector would need both target events. Echoes on one bearing give a signed radial speed from the slope of range versus radar time. Independent bearings and a recoil measurement would supplement this for a general trajectory.

In a separate benchmark with supplied collinear source and receiver motion, each observer first calibrates its clocked rulers at distances 2 and 5. A third ruler at distance 7 is held out. Both receiver calibrations predict that held echo once the individual turnaround latency is removed. The observer then measures five clocked echoes of the same tagged target. A second clock read **at the tag** is relayed with the reflection record. The first two echoes at A fit the signed motion. The prediction is tested on late receipts at B, including the target clock.

In one prepared case A reads a speed of **0.549–0.551** in signal-speed units and B reads **0.298–0.300**. The two predictions use the independently surveyed relative frame speed of 0.30. Relativistic composition gives about 0.299. Subtracting the speeds gives 0.250. The tag's ticks per local tick were **0.834–0.836** at A and **0.953–0.956** at B. In the co-moving control A still reads about **0.30**. B reads **−0.00039 to +0.00039**, sees all five ranges compatible with **3.666–3.671** ruler units and receives **0.999–1.002** tag ticks per local tick. The forecaster rejects the shared-clock model on all four relativistic preparations and rejects the relativistic model on the separately generated shared-clock control. This verifies the discriminating clock and range comparison. The test uses a supplied signal and clock law to generate each benchmark's points, so it does not establish those laws in the native repair network. [Benchmark count and timestamp records](radar-rest-test.json) · [Proper-time theorem and its hypotheses](../../../../Lean/Time/ProperTimeCalibration.lean)

## A relativistic consistency test on the charged-pair guide

At a fixed stock count and electric charge, two separately prepared pair modes have positive stationary gaps $G_s>G_t$, with $s$ the weak singlet and $t$ the weak triplet. Compare their phase difference at the **same** translation momentum label $K$. Under a common relativistic energy law on one vacuum, with a common nonzero physical momentum $p(K)$, the difference would be

$$
D(p)=\frac{G_s^2-G_t^2}
{\sqrt{G_s^2+c^2p^2}+\sqrt{G_t^2+c^2p^2}} .
$$

It decreases in $|p|$ for any positive $c$. A shared energy offset per stock cancels from the pair readings. If it is instead added to the two proposed positive rest energies before applying this formula, the ordering and sign test persist. Fresh phase measurements on the recorded 18- and 30-port guides find that the gap **increases** at all twelve nonzero modes compared with their local stationary control. On the 30-port guide it rises from 0.996323530 to 0.996674600 at momentum index 3, with sampling error below $5.1\times10^{-9}$ per gap. The pair wave in relative coordinates independently gives the same lines. This excludes treating the two bare guide bands as free relativistic energies under one momentum and energy calibration. The band comparison does not equate equal momentum with equal velocity or measure a transported proper clock. [Phase experiment and detector records](../particles/standard_model/pair-clock-motion.json) · [Independent pair spectrum](../particles/standard_model/INDEPENDENT_COMPOSITE_CHECK.md) · [Mass-shell theorem](../../../../Lean/Geometry/MassShellKinematics.lean#L70)

The material control now has a repeated, target-dependent network echo. Returning native echoes for an intact freely released excitation, with synchronized survey, bearing and an independently calibrated local proper clock, would be needed for physical distance and velocity. The stationary pair can test the readout chain. The guide dispersion comparison shows which identification cannot be carried through that chain unchanged.

Replay from the respective checkouts.

```sh
# reverse-engineering-reality
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.radar_rest_test --verify
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.pair_clock_motion --verify

# large-defect-collider
node tools/birth-radar.mjs --verify
```
