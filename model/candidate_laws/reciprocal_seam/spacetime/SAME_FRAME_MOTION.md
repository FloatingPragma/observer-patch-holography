# Can two Level 202 observers track one release?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

On a held Level 202 guide, a forward phase gradient increases the chance that the local detector at `1431127805` and the later detector at `1431127802` both read the sole mobile lower stock. **Opening the actual reciprocally enrolled side links reverses that contrast.** A native record audit finds no second clocked observation of the chosen original birth. The finite detector experiment discriminates two material transport responses on the certified wiring. It does not provide a velocity in the reconstructed volume. [Count laws and native receipts](same-frame-motion.json) · [Replay](same_frame_motion.py)

## The native records

Formation `4293383343` supplies source `1431127786` and partner `1431127797`. Their primary report joins source slot 0 and partner slot 2 (material mouths 0 and 3). Source and distinct booked recipient `1431127787` compare slots 1 and 1 (mouths 2 and 1). The source reads a return clock with exposures 98 and 182. Its recipient records byte 18, which is a copy of the source comparison, not a local arrival timestamp. The original partner reads its own half of the pair on axis 1. Neither of these two stations nor the three candidate detector stations has an independent arrival clock for this launch. Authentication checks all 46 fixture cells and 57 geometrical gateways against the pinned Level 202 data. Fifty-one gateways are reciprocally enrolled on this native archive.

## Two station observations on the same prepared release

Use the locally formed weak singlet to herald a lower stock after four exchange exposures at `1431127805`, mouth 2. The replay gives a positive herald probability of 1.5477% on the archived enrolled wiring. Use the same herald to commission a one-stock packet in the held 30-port guide with zero, forward or reverse phase gradient. Zero gradient is a vanishing mean current control on the guide, not proof that a localized object remains parked. From each prepared release compare a coherent cell-wide lower-stock query by A (`1431127805`, exposure 1) with a later local query by B (`1431127802` or, on separate replicas, `1431127797`). Exposure 4 was withheld from parameter choices. Compare the held guide with a second arm that opens all material links of the certified 46-cell patch except the six gateways whose archived enrollment is absent. Both arms have the same prepared wave and tag. A reports only occupancy, preserving within-cell coherence. These are finite Born probabilities, not sampled physical runs.

Both positives identify the same operational marker on each conditioned release because this comparison sector conserves the only lower stock. This does not show that the released marker retains any topological invariant of its formation. In particular the initial port-specific herald resets the spatial marker to a specified port. It cannot preserve phase information in that sector. The follow-up to that earlier obstruction keeps the **intermediate** A read coherent, then asks whether the previously seen phase-directed guide transport survives a two-station material read with the actual side branches present. Port-specific versus cell-wide herald (recorded LDC path `science/RELEASED_TAG_RECEIPTS.md`)

| Joint A and B (`1431127802`) positives per prepared release | Zero phase | Forward guide phase | Reverse guide phase |
| --- | ---: | ---: | ---: |
| Held 30-port guide | 1.0978% | 6.7191% | 0.2024% |
| 552 material ports with archive-enrolled side links open | 1.1119% | 0.6368% | 1.6666% |

A sparse exponential and a separate spectral calculation agree on all propagated amplitudes. For the coarse intermediate query the joint probability is $\lVert P_B U(t_B-t_A)P_A U(t_A)\psi\rVert^2$. The uninterrupted B probability additionally contains interference between the propagated positive and negative A branches. In the held guide reverse arm at `1431127797`, performing the A query and leaving its answer unread changes B's exposure-4 reading from **75.22% to 64.57%**. A positive A-to-B track is thus a result for this measured instrument, not a passive sample of the uninterrupted guide's centroid. In the open arm changing only the first two internal heads of the **fine** detector at A by a 45° basis rotation redistributes its first two forward-arm head probabilities from **3.12%, 7.04%** to **9.38%, 0.78%** while the total A probability remains unchanged. Actually performing the rotated fine measurement can change the joint downstream observation by **0.457 percentage points**. This is a local rotation of the material readout basis, not a survey of the reconstructed orientation of a second observer.

## What is still needed for a same-frame velocity

Two independent observations of the same tagged event must have a calibrated relative axis and clock, and their reconstructed positions must agree after the fixed offset. This requires a formation marker that survives local interrogation or independent blind records of a shared event, a second locally clocked reading, and a fixed spatial survey. The measured ordering with branches open gives a holdout for any proposed same-frame meter. The earlier guide prediction cannot be used as a velocity or to calibrate that meter. [Independent range requirements](STATIONARY_TAG.md) · [Existing calibrated trajectory controls](RELATIVE_MOTION.md)

From the RER root, set `MATERIAL` to the certified Level 202 table folder, `PORTS` to its archived `ports.u8`, and `LDC` to the Large Defect Collider checkout.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.same_frame_motion "$MATERIAL" "$PORTS" "$LDC/docs/LSS/data" --verify
```
