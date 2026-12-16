# Signed field turns on the six-holder neutral guides

**One-write field comparisons recover all five contacts on every guide.** In the response calibration of holder 6 the sites 2 and 5 are each at squared range \(7h^2/4\) from the midpoint of 34. Their mutual squared range is \(4h^2\) on one guide and \(7h^2\) on two others. Here h is one calibrated contact length. A control using the local response at holder 2 gives different ratios.

[Calculation](guide_scale.py) · [Extract and response tables](guide_scale.json) · [Independent slot checks](test_guide_scale.py) · [Neutral guide](../row_26/crossing_bit.md)

## 2a · Which comparisons are available?

Take [the same six names in order](../row_26/offset_inputs.json) in entries 1235, 1544 and 21352 on Level 202 r13952, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. The 128 extracted records give index, owner, core bit and triples of native ports, neighbour indices, reciprocal slots and primary electric outcomes. Mounted replay checks the manifest and file sizes, reads just the required records and verifies the extract digest. The full arrays are not rehashed.

Follow the [enrolled face rule](../../../reciprocal_seam/SPEC.md#electric-seams). An electric entry of −128 means absent, distinct from an enrolled quiet zero ([producer](../../../reciprocal_seam/coupled/electric_run.cpp#L127)). Walk the next enrolled slot cyclically after each reverse slot. The eight faces touching each guide close locally. Compute oriented area in elementary hexagons as in [the patch test](mark_fields.md), counting both traversals of a bridge. Ignoring enrollment would wrongly give eight unit faces on every guide.

On matched copies with matter stopped, excite each outward slot at holders 1, 3 and 5 with opposite unit flux pulses. Take half the difference of outward electric samples at all available slots after one matched continuing write. Also measure each holder's three by three self response. These are simulated follow-ups. For rows u and v the signed response is \(v A^{-1}u^\top/3\), with A the diagonal of face areas. Only listeners on the excited faces can respond. The receipt stores nonzero transfer blocks in receiver-by-sender order and self blocks scaled by the indicated denominator. Nonzero magnitudes are at least \(1/18\). A dead band of \(1/36\) preserves signs and zeros at absolute errors strictly below \(1/36\). Positive gains preserve exact signs but change noise margins.

| Entry | Listeners including senders | Areas above 1 | Ambiguous off-guide slots | Square 25 in units \(h^2\) |
|---|---:|---|---:|---:|
| 1235 | 34 | 3 | 1 | 4 |
| 1544 | 33 | 2, 2 | 2 | 7 |
| 21352 | 61 | 4, 4, 6 | 3 | 7 |

Each guide contact has a unique [negative and two positives](mark_scale.md) among listener rows, fixing the peer and both slots. Its ends share two faces, with a distinct third on each side. Up to independent permutations, sender rows are A−B, B−C, C−A and receiver rows B−A, A−D, D−B for four face labels. The first slots match directly. Each remaining sender row is blind to just one receiver row, the one in the matching position. Both zeros thus align **all three axes** without the decoder knowing local handedness. The tests scramble slots and change gains. Removing a direct response breaks the inference.

## 2b · What length and angle are fixed?

Use holder 6 as the reference in each group. Its self response is \((3I-\mathbf1\mathbf1^\top)/3\). After normalization by a diagonal entry the three unit responses have pairwise cosine −1/2 and span a plane. Transport their names by the slot matches. Add one selected vector per step, alternating signs since the two ends read opposite outward signs. For count difference z the squared norm in units of \(h^2\) is

\[
 (3 z^\top z-(\mathbf1^\top z)^2)/2 .
\]

The [held check](test_guide_scale.py) uses the original reciprocal slots and independently aligned port directions to recover all 45 squares. The inner consecutive squares are 1 and the 24 and 35 squares are 3, so both interior angles are 120°. For O the midpoint of 34, \(4d_{iO}^2=2d_{i3}^2+2d_{i4}^2-d_{34}^2\). The receipt gives these values under **midpoint_fourths**. Although the inner radial readings repeat, \(|X_2+X_5-2O|^2/h^2=7-d_{25}^2/h^2\) is 3, 0, 0. Sites 2 and 5 bracket O on a line only in the last two cases.

This calibration assumes additive transported displacements in one response norm. Transporting the weighted self response at holder 2 instead gives squares 23, 34, 45 in ratios \(4:4:6,\ 3:4:3,\ 24:15:24\) respectively. A change of units cannot remove this difference. A cyclic-invariant quadratic standard selects the first shape as in [the contact ruler](mark_scale.md). The records leave the proper length unit and enclosing volume open. The [six-site release](../../SPEC.md) has no active face cycles. This separate stopped comparison supplies a blank on the same names. A changed common initial field cancels on the fixed linear channel. No source-dependent light travel is inferred.

## A comparison independent of the metric anchor

Use the negative entry of the all-nonzero row from 3 to 2 to select the sender slot j at 3 facing 2. From 5 to 4 take the all-nonzero row k at 4 facing 5. Read just entry (k,j) from 3 to 4. For entries 1235, 1544 and 21352 the zero-based (j,k) are (2,1), (0,2), (2,1) and the signed readings are **−1/3, 0, 0**. Neither slot is on the shared contact 34. By the two-zero matching rule the selected slots align precisely when the reading vanishes. Steps \(x=X_3-X_2\) and \(z=X_5-X_4\) have the same path parity. Thus in an additive plane with distinct transported directions, \(x=z\) on the last two guides only.

For the [enclosing ball comparison](../row_26/profile_area.md), use any one positive definite inner product on that plane. The F minus R profile on sites 2 through 5 is \(C(-1,1,1,-1)/2\). With the common kernel \((r^2-\|X-y\|^2)/r\), its response is a constant plus \((C/r)\langle y,x-z\rangle\), up to the same positive conversion. Adding the changes of centre 2→3 and 5→4 therefore gives \((C/r)\|x-z\|^2\) in that convention. The positive versus zero prediction survives a common anisotropy. The field records establish the axis comparison. The shared spatial interpretation, full enclosure at every centre and independent response are still required.
