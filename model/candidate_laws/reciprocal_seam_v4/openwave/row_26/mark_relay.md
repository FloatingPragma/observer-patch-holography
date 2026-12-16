# One colour clock and two optical ranges

**On each of two six-holder trees, the earliest confirmed returns from C and D reach A at the same write with the same probability. Their optical ranges differ.** Four short returns and one straightness check give a more successful comparison. They predict AD/AB = √3 in a flat chart, against 2 from the full relay delay. The held optical ratio selects √3.

[All paths and rates](mark_relay.json) · [Replay](mark_relay.py) · [Native sector checks](test_mark_relay.py) · [Optical clock](screen_clock.md)

## 2a · Identifying the same reports

Use the [enrolled patch](screen_patch.py) and [paired readings](screen_inputs.py) on Level 202 r3000, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each column below lists actual holder names. Run the two trials separately, always comparing within a column. Observer 0 at 1597151118 can compare the results to the calculated optical products registered on the same pairs.

| Station | Report | First holder | Second holder |
|---|---:|---:|---:|
| A | 2388 | 1597152313 | 1597158457 |
| B | 3677 | 1597152319 | 1597158463 |
| C | 3673 | 1597152310 | 1597158454 |
| D | 4008 | 1597152305 | 1597158449 |
| E | 2372 | 1597152301 | 1597158445 |
| F | 2383 | 1597152309 | 1597158453 |

These are two follow-ups. The material one uses fresh loads on the [registered v4 release](../../SPEC.md#which-clock-and-which-order). Optical values are calculations with supplied scalar fields. No field click or colour echo is claimed in the archive. Only A through D enter the main test.

## 1 and 2a · Keep the same active tree

Isolate the union of the two shortest patch paths from A to C and D. They share their first three links, with B two links from A. All six pair paths on this tree are also shortest in the deposited patch. Hold all other edges fixed. Put 1 everywhere and supply 3 at the sender just before the first service towards its target. Both labels carry the same charge. For a concrete fixed exterior route one unit per holder along the tree towards A and export the total through one unused contact there. Every tag position has the same electric price.

Each participant counts its continuing writes including waits. Let P be the number of writes between successive services of one repeated link. At the first possible arrival ask the target whether it has 3, retaining that flag. Read the sender on the same trial for a return. The far measurement is an intervention. Use fresh attempts at each appointment and count misses. A home hit without a far flag could be a tag that never left.

For a simple path \(v_0,\ldots,v_L\) the first confirmed home event is **LP writes after the first outward contact**, in either direction, with probability
\[
 2^{-2L-H},\qquad H=\deg(v_L)-1+\sum_{i=1}^{L-1}(\deg(v_i)-2)
\]
where degrees refer to the active tree. If consecutive edges fire δ writes apart going out, they fire P−δ apart coming back. The last link repeats after P. Each interior vertex encounters each off-path service once during its two complementary carrying intervals. The target encounters all other services once during its hold. An excursion cannot return along the same edge within any such interval. At every required stay or hop the partial exchange multiplies the probability by 1/2. The result extends the [path comparison](priority_echo.md) to forks.

| Directed trials | Elapsed periods | Joint probability |
|---|---:|---:|
| AB, BC, BD, CD | 2 | 1/32 |
| AC, AD | 4 | 1/512 |

The patch specifies enrolment. The result needs no numerical priority assumptions. The tests exponentiate [Sector](../../dynamics.py) generators for all 120 priorities of each tree, including all twelve directions. Reversing can change the number of required stays. Both long outward trials start on the same contact and each far leaf holds the tag for one period. Subtracting that common hold cannot separate their durations. Far **arrival phases** within a period can differ.

## 2b · Hold out D

Use the elapsed periods divided by two as a proposed range. A Euclidean interpretation of all six values is impossible. AB = BC = BD = CD = 1 and AC = AD = 2 would place C and D at the same point. Instead calibrate only the four short returns as equal lengths. Take AC = 2 as a straightness condition, independently checkable by the repeated two-port displacement AB = BC as vectors. Then BCD is equilateral and A is the reflection of C in B. Thus \(AD^2=3\). No clock rate or overall scale enters this prediction.

The two registered displacements agree between columns for each comparison from A. On that equal-arm class let \(u_j\) be the squared optical range in width units, h the lag per width, and g a common positive gain. For the first complex ratio \(R_j\),
\[
 Z_j=1/R_j=g^{-1}[1+(-h^2+2ih)/(1+u_j)] .
\]
Use only B and C to obtain \(h=-2\Re(Z_B-Z_C)/\Im(Z_B-Z_C)\) and \(g^{-1}=\Re Z_B+(h/2)\Im Z_B\). This gives \(h\simeq1,\ g\simeq1,\ u_B\simeq1/256,\ u_C/u_B\simeq4\). Predict the complex ratio at D. The error is \(4.37\,10^{-11}\) or less for \(u_D=3u_B\), versus .00218 for \(4u_B\). Even independent positive gains cannot remove the −.001953 radian phase contrast D versus C. The errors compare calculated central values. The two-point inverse uses a small difference and needs calibrated precision.

**Converse control.** Add one shortest patch path to E on each tree, keeping C and D active. Both enlarged comparisons are ten-holder trees. E and C give the same recorded optical product against A. The first holder of A needs six periods to E and four to C on this tree. The second needs four to either. Added branch holds change the probabilities as predicted. Separately F has two-link paths to both E and C in both columns. These are patch routes, not extra simultaneous services on the same tree.

The test rejects a universal scalar conversion of this earliest confirmed contact interval to direct optical range. It leaves the angular choice of local directions, the equal short-length interpretation, and the link of a write to proper duration to be established independently. The result concerns these isolated trees and this timing convention only. It assigns no speed to a path outside the supplied patch.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_relay` at the repository root.
