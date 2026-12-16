# Can the distance between the two lowers supply the area?

**2a → 2b · The balanced comparison can pass by itself.** A second
preparation rules out any monotone function of this separation as the
stationary area, on the proposed material ruler.

[Replay](test_q_separation.py) · [Release](q_release.md) ·
[Two trits](q_joint.md) · [Material ruler](../row_27/rail_order.md)

Use the simulated Level 202 r3000 DE release, shot 0, seed 2026120202,
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
A,B,C,D close after BC then AB and CD. Compare each sharp word with
the first continuing field record at Q and BK. In the [eleven-home
guide](../row_27/eleven_faces.json), B and K are 1597177784 and
1597177787. Neither Q endpoint 1597177412 or 1597177456 belongs to
the guide. The guide supplies contact labels, with no way here to
assign a proper area to either receiving face.

## What survives on the four words?

Relative to AD the only electric changes are +4 on AB if B is lower
and −4 on CD if C is lower, in thirds. Hence every fixed linear
reading of these differences has rank at most two across the words.
The [registered outgoing ports](../row_27/rail_match.json) along
AB, BC, CD are 3, 2, 3. For the material comparison supply one common
orientation and contact unit. From the upper three by three projectors
P in the [v4 chart](../../charts.py), use the twelve signed contrasts
`tr(P_k (P_m − conjugate(P_m)))/2` as the step for port k.
These are calculated calibration values. No angular trials on the Q
release are assumed.

Write the three steps as x, y, x. They have unit length and
x·y = c = 1/√5. The sum of the two lower positions relative to AD
is then −X x for the Q trit X. This contrast has rank one. In
contrast GA, AB, AJ have Gram determinant above .22. The first BK
trit Y distinguishes AD from BC even when the position sum agrees.

| Word | AD | AC | BD | BC |
|---|---:|---:|---:|---:|
| X | 0 | 1 | −1 | 0 |
| Y | 1 | 0 | 0 | −1 |
| Squared lower separation | 5+4c | 2+2c | 2+2c | 1 |

## A held test of the area rule

For **any** common positive metric with the same repeated step x,
the AD,BC mean square exceeds the AC,BD mean square by
`(|2x+y|² + |y|²)/2 − |x+y|² = |x|²`. On the calibrated ruler
the mean squared separation therefore has slope −1 as the total
AC,BD probability increases with equal signs. Multiplying by ln 2 / η
would cancel the Q entropy slope at the uniform reference.

Now shift probability from BC to AD. The squared separation changes
by 4+4c per unit shifted, while both trit entropy derivatives vanish.
If the [three variations](q_tangents.md) are admissible at fixed volume,
[stationarity](q_scale.md) requires equal areas on AD and BC at each
receiver. Their distances bracket the other two strictly. Even a
weakly monotone assignment would have to be constant on the sample
and would then fail the balanced test. This uses the calibrated ordering.
The ordering survives errors below .94 per squared separation.

The bias variation allows second-order preparation cost. Exact original
exposure alone does not give this exclusion. Other area rules, including
ones using more than the separation, remain open. An independent local
ruler on the receiving faces is still needed.

## Three corners on each receiving rim

The larger [contact patch](screen_patch.py) includes all twelve rim
links. Take alternate corners on the reverse side of each receiving
dart, in the even bank of the patch. Omit the prefix 159717.

| Rim | Corners in order | Odd home between successive corners, including the return |
|---|---|---|
| Q | 7415, 7458, 7456 | 7413, 7459, 7412 |
| BK | 7764, 7765, 7787 | 7767, 7786, 7784 |

For each side subtract the two even corners' outward steps to the
intervening odd home, using one common trit frame. Both triangles
use the same three differences of ports 3, 1, 10 in cyclic order.
Their unit vectors have pairwise product −c. Each triangle closes,
with squared sides 2+2c and area √3(1+c)/2 in squared contact units.
The orientation matters. Adding all six raw outgoing steps round
either rim leaves squared error 2−2c because ports 8 and 10 are
not opposite.

This calibration uses no scalar field amplitude. The same contacts
and port rules give the same triangle on every word. Even allowing
fixed site factors and a common length drift per word, their area
ratio stays fixed, failing the [two-receiver test](q_ratio.md).
These are triangles of registered contacts. Turning them into physical
areas requires a separate comparison of how the length unit at Q
changes relative to BK across the closures.

Run `python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_q_separation.py`
from the repository root.
