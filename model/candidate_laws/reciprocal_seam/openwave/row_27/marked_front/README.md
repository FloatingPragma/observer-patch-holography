# Which signal reaches the neighbouring clock first?

Observer 0 (O, offset 1597151118) and neighbour A (1597151106) identify two reports. O records them at versions 0 and 7. A records them at 1 and 8, both through local slot 2. On a separate commissioned electric replay of the same enrolled aperture, two opposite local exchanges at O’s seam give signed changes of +1/9 and −1/9 at A’s private seam at the first later appointment. An independent source exchange changes A’s background reading. It preserves both marked responses, including their arrival times. [Complete receipt](readings.json) · [Native replay](measure.py)

## What each observer read

**Original sharp reports.** O’s home report identifies origin 1597151118 and load 2. The second report identifies origin 1597150811 and load 0. It first reaches O at O7 and is relayed to A8. On nine fixed-enrollment replicas, independently choosing each origin’s opening value from 0, 1 and 2 yields all nine distinguishable ordered payload pairs at O and A. A had neither mark before its respective first receipt. The shared four-tip table fixes both marked event pairs and the actual ingress in its credited order. Productive journal versions are local records. [Release material and manifest hashes](../../row_28/comoving_echo/shared_order/material-neighbours.json)

**Electrical marks.** Use all 14 complete enrolled faces in that table. On charged, Gauss-balanced local preparations, book an exchange across 1597151118–1597151113, then exchange the same two stocks back at appointment 7 while the field continues evolving. The comparison with the first exchange withheld isolates the first mark. Withholding only the second exchange preserves the history of the first and isolates the second. A reads its own disjoint seam to 1597150785. The common receiver face, neighbouring source seam and both native curl updates are explicit in the replay. One booked update per local record is an instrument setting. The electric data are fresh marked preparations on these named seams, distinct from the historical origin reports and their payloads.

| Preparation | A’s reading |
|---|---|
| First mark, ordinary and switched nearby source | Zero at launch, +1/9 at 1, +19/81 at 2 |
| Second mark on the evolving field, both sources | Zero through 7, −1/9 at 8, −19/81 at 9 |
| Delay first launch by one appointment | First response moves to 2 |
| Withdraw just the common face | Both tagged differences remain zero through 9 |
| Raise the absolute threshold from 1/10 to 1/5 | First detection moves from 1 to 2 on the same trace |
| Change first curl step on separately commissioned copies | Steps of 1/3, 1/6 and 1/12 produce 1/9, 1/36 and 1/144 at the first read |

The source switch exchanges a charged and neutral stock on 1597150796–1597150790; those owners are disjoint from both launch and sensing seams. Its background reaches the detector. Superposition explains the observed equality of the tagged response on the matched, fixed face schedule. One face carries the launch-to-tap difference on the first update. The two successive native curl kicks each contribute a factor of the step h, giving the private reading +h² or −h². A finite sampling cadence, a threshold, a face booking or a changed curl schedule each carries its own timing interpretation. [Electric law](../../../electric.py) · [Finite signed-response algebra](FirstArrival.lean)

## What the clocks and the geometry distinguish

The two local phase panels belong to the previously commissioned one-pulse hand at A and two-pulse hand at O. On the corresponding local journal records, O measures 10.1310212 calibrated phase units between its marks and A measures 10.1256741. The ratio **A’s elapsed spacing / O’s elapsed spacing** is 0.9994722. Its simultaneous counting box is **[0.9946187, 1.0043416]**, conditional on the previously fitted affine gains. The actual journal tag pair is selected by its distinct first ingress and fresh identity. The electric replay explicitly registers its launches and read appointments with those same local labels. The phase panels are shared across the matched source arms; they provide no independent source-on versus source-off clock samples. [Calibration and detector counts](../../row_28/comoving_echo/shared_order/calibration/README.md)

Both journal pairs are actual direct credited edges. The common timelike construction supplies an upper bound of 226981/212400 for each link’s optical transit along its booked geometric route, while the assigned coordinate interval between the records is 9/8. The strict margin is **11969/212400**, or 0.05635 chart-time units, even for the maximum tested mass. The chronological future of an emission in the smooth domain is open. If a continuous receiver is inside it at a recorded mark, an earlier point on its trajectory is already reachable. A physically established **earliest unrestricted wavefront** at either marked endpoint would therefore exclude that geometric construction. A guided mark, a threshold crossing or a discretely sampled first detection can occur after this unrestricted boundary. The first new journal word and the first resolved private electric sign establish those particular instrument readings. The absolute propagation paths, proper rates, and station placement required to infer a physical redshift or Shapiro delay remain open. [Einstein-domain hypotheses](../../row_28/comoving_echo/shared_order/einstein_domain/README.md) · [Earlier-accessibility proof in Lean](FirstArrival.lean)

A separate held comparison on the constructed radial segment would support clocks at isotropic radii 32 and 33 and send the *same* two radial pulses outward. Under that station and proper-clock identification, the receiver-to-sender spacing ratio is 1, 16899/16891 or 4225/4221 for mass lengths 0, 1/2 or 1. All three lie inside the current counting box. The construction marks only the inner and outer locations of O0 and A1. Identifying O7 and A8 with those same supported physical stations requires independent ranging or a proof. The fitted reporters may accelerate and the two arms do not perform such a survey. A distinct construction puts both marked event pairs on first radial light rays while preserving the other order comparisons and all 32 clock intervals. It supplies flat and curved examples and a separate forecast for supported clocks on one of its own radial segments. [Two first-light comparisons](../two_light_arrivals/README.md)

From the research checkout run the replay below. Adding `--archive` verifies the deposited topology and stocks against the bounded reads of both mounted Level 202 cuts. Clock panels come from the radius-3000 run.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.marked_front.measure
cd Lean
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_27/marked_front/FirstArrival.lean
```
