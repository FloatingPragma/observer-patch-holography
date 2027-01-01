# One mixed purchase distinguishes two receipt calibrations

**2a and 2b · [Contact charts and priming](../../../experiments/tidal_shape/reply_area/extension/README.md) · [Signed books](books.json.gz) · [Exact replay](check.py)**

Give U 18 units and D 54 units together. In both openings B records **18** receipts. W records **27** with E at U and **30** with E at D. A single conversion of W's receipt rate relative to B's fits both sources separately. It fails for this joint purchase. The source counts must be independently agreed. Allowing an extra conversion of D's funding can hide the difference again.

[Two joint measurements and a stationarity test](SELECTION.md) select the uniform weights on 144 patterns. [W’s seven-entry test](SEVEN.md) identifies the opening even after arbitrary earlier purchases that have cleared.

**If the split is hidden**, even complete ordinary books at B and W can agree. [A purchase on W’s first receipt](HIDDEN.md) separates those openings and predicts a reading at U.

## What did the readers compare?

Take the five-reader extensions of U–B–W–D on six Level 2 and bounded Level 202 placements. E is an extra worker attached either to U or to D. In each opening use one resident and one extra unit at each worker. Let those purchases clear. Give the new grants to U and D on the same copy of the primed bank before another service. Count receipts at B and W from the primed books until clearance. Both receive only ordinary payments. Keep each outlet's number and test both inlet priorities. Using both traversal orders is a check on execution.

For a given dose the pair records $N_B,N_W$ and compares the ratio $R=N_W/N_B$. This reading ignores the ordering of their receipts. It does not identify their elapsed time or an affine calibration of every event. The work volumes of U,B,W,D agree [under this move of E](../../../experiments/tidal_shape/reply_area/extension/README.md). Other work sections can change.

| Grants at U, D | E at U, receipts at B, W | E at D, receipts at B, W |
|---|---:|---:|
| 144, 0 | 72, 27 | 63, 24 |
| 0, 144 | 24, 63 | 27, 72 |
| 18, 54 | 18, 27 | 18, 30 |
| 54, 18 | 30, 18 | 27, 18 |
| 72, 72 | 48, 45 | 45, 48 |

The first two rows come from independent [single-source purchases](../../../experiments/tidal_shape/reply_area/extension/books.json.gz), both as one batch and as single grants. The last three rows are new simultaneous purchases. Every entry holds on all twelve placement and priority choices at that attachment.

## The prediction and the remaining ambiguity

Write $u,d$ for the numbers of extra units given to U,D. For purchases returning every hand, predict

$$
 R_U(u,d)=\frac{9u+21d}{24u+8d},\qquad
 R_D(u,d)=\frac{8u+24d}{21u+9d},
$$

where the subscript is E's neighbour. Both pure purchases fix the **same** relative conversion, $R_D/R_U=64/63$. For every positive mixture,

$$
 R_D-\frac{64}{63}R_U=\frac{6912ud}{63(21u+9d)(24u+8d)}>0 .
$$

At $(18,54)$ the converted prediction is $32/21$, missing $5/3$ by $1/7$. Equal purchases miss by $4/35$. A conversion of W relative to B alone is excluded. If the number of units assigned to D could also change relative to U, the ratio alone would leave an exact alternative,

$$
 R_D(u,d)=\frac{64}{63}R_U(7u,9d).
$$

The purchases control this possibility by keeping the units and their registered counts fixed. Only the ratios have this ambiguity. The separate counts are additional observations.

## Which doses return every hand?

Write $t$ for the complete turns of the five readers in order U,B,W,D,E. Each turn issues once through each door. When all hands return, payment balance gives $(3I-{\rm adjacency})t=(u,0,0,d,0)^T$. With E at D the solution is

$$
 144t=u(55,21,8,3,1)^T + d(3,9,24,63,21)^T.
$$

With E at U reflect the first four coordinates and exchange the sources. The reader checks the equations on the actual charts. Uniqueness follows since a harmonic maximum propagates to a collector. Multiplying the B and W entries by three gives their receipts and proves the rate formula. The same ratios describe the limiting counts along fixed funding proportions at clearance by [bounded remainders](../FLOW.md#if-the-funding-can-move).

For restoration on both charts it is necessary that $55u+3d$ and $3u+55d$ vanish modulo 144. Since $55^2=1$ modulo 144, $u=-21d$ and $d=-21u$ modulo 144. Both doses are multiples of 18. On dividing by 18 the two quotients must be three times each other modulo eight. The smallest positive sum of quotients is four, giving exactly the two ordered splits of 72 in the table. Equal doses require at least 72 units each. The measured restorations prove attainability without assuming that every integral solution is reachable.

## Controls and reproduction

All 72 mixed purchases in the table restored the hands. Removing one grant from either side of $(18,54)$ or using $(71,71)$ failed to restore them on all 72 controls. Reversing the first service lane after priming in the independent replay changes the joint books in all 144 cases while preserving both receipt totals and the final hands. The recorded lane follows from the priming service, including its two empty halves. The two funded sites are on opposite lanes.

Run `python3 -IBS check.py`. It verifies the original and new archive digests, reads the two pure rows, checks the minimality calculation and reconstructs every new book including the controls. Run `python3 -IB acquire.py` with NumPy and a C compiler to repeat the native grants and compare the bytes. Only the stated contact charts, preparation and issue rule are used. The laboratory supplies the grant sizes, opening comparison and clearance.
