# One-clock returns at the Q and BK corners

**2a · Both receiving rims give the same timing panel on AD, AC, BD and BC.**
A return between the rims connects the two clocks. **2b ·** Under a
stationary turn rule the intervals fix relative write durations. Turning
these into physical side lengths still needs an endpoint calibration.
Changing the port at one corner can even reverse which mirror answers first.

[Exact coefficients](q_triangle.json) · [Calculation](q_triangle.py) ·
[Forward replay](test_q_triangle.py) · [Contact triangles](../row_26/q_separation.md) ·
[Earlier return protocol](port_clocks.md)

## Which observers compare

Use the [Q release](../row_26/q_release.md) with DE, release
`20261203-electric-seams-v1`, Level 202 r3000, seed 2026120202, shot 0,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Close sharply after BC then AB and CD,
park matter and advance the field once. On separate copies the original
(Q, BK) means are (0,−1), (2/9,−13/9), (−2/9,−13/9), (0,−17/9)
in word order. Keep every word. Start a fresh return trial here.

Add 1597170000 to each number. Each corner uses one outgoing port
for both launch and reception. The two entries in the home column
reverse the original Q and BK readings. The two rims have disjoint
incident face sets at these ports. Within a rim the ports share a face.

| Rim | Home | Other two corners |
|---|---|---|
| Q | 7456→7412 | 7415→7413, 7458→7459 |
| BK | 7787→7784 | 7764→7767, 7765→7786 |

Each sender counts its continuing field writes from a local signed
launch. Give the [electric phase](../row_26/q_action.md) exp(−iℓE/6),
ℓ = ±1. On each assigned mirror give exp(−iσE²/12) before every free
write, σ = ±1 or off, fixed throughout. These are supplied local
controls and can cost work. In the registered normalization a phase
subtracts ℓ/A from the outgoing face's magnetic variable Φ/(3A) and
adds ℓ/A on the opposite side, using each side's own weight A.
The mirror uses σE in place of ℓ. The updates are linear on first
moments, so the same replay holds on regular field copies with these
initial means. No intermediate sharp question of conjugate fields is used.

Measure the sender's electric mean on fresh copies per stop.
Half-difference the launch signs to remove the entire unpulsed history
at that mirror setting. Across mirror signs take the half-difference
(odd), or half-sum minus off (even). With two mirrors average over
independent signs weighted by their product (mixed).

| Comparison | First one-way coefficient and write | First odd | First even |
|---|---|---|---|
| Each side, both directions | −1 at 1 | 1 at 2 | at 3 |
| Home to home, both directions | −1/18 at 2 | 1/324 at 4 | at 5 |

One-way controls require aligned stops. The echoes require only the
sender's count. For first transfer k at d, symmetry gives k² at 2d
and k² times the mirror's one-write self transfer at 2d+1. Indeed
the [free recurrence](../row_26/q_snapshot.py) sandwiches a polynomial
in the symmetric area-normalized face Laplacian between identical
weighted incidences. A second mirror visit costs at least one more
write. The mixed term at either home is **−2 at three**, the product
of three side transfers in each order. It cannot start earlier.
The direct replay keeps feedback throughout. From initial closure
through the last stop a free path crosses at most six face boundaries.
[Three layers](../row_26/q_exterior.md) around both ends cover every
such path, restarting at any local intervention.

## What the clocks establish

Write cᵢ for time per local write in any one word. Assume a repeated
reflection adds a fixed local interval αⱼ+wⱼ at mirror j, independent
of the sender. Here αⱼ is the bare self response and wⱼ the extra
turnaround. The even minus odd gap gives cᵢ = αⱼ+wⱼ. Each pair of
corners on a rim shares a mirror, fixing one rate per rim. One bridge
gap now fixes equal rates across rims and predicts the reverse even
return at **five** from its odd return at four. No clock origins enter.
If each onset has error ≤δ<½ write, the ratio of two rates compared
at one mirror lies within a factor (1+2δ)/(1−2δ) of one. Two such
comparisons connect the homes. Exact counts alone give no bound on
a continuous arrival within the final write.

For a stronger inference, identify the bare self interval with one
full local write. Then wⱼ=0. With reciprocal additive travel dᵢⱼ
and sender overhead bᵢ, the odd interval is 2dᵢⱼ+bᵢ+wⱼ.
Reciprocity makes b common. In write units the three-side time is
3(2−b)/2+b=3, fixing b=0. Sides cost one, the bridge two.
A common speed and flat triangles would give equal areas on every
word, failing the [opposite slopes](../row_26/q_ratio.md).
A common clock drift per word does not affect this ratio.

The bare self calibration matters. In each rim choose independently
0<λ≤1, side and bare self duration λ, and b=w=1−λ. Set bridge
duration 1+(λ_Q+λ_BK)/2. All the onsets above, including local
self plus overhead, agree. Swapping λ_Q=½ and λ_BK=¾ reverses
the area ordering. This is an ambiguity of the timing interpretation.
The amplitudes would need their own physical link to length.

## Hold out a corner with different ports

Rows below change only the home port. Columns change the fixed mirror.

| Home ports in order | Mirrors in order | Odd return writes by row |
|---|---|---|
| 7456→7459, 7456→7432 | 7415→7414, 7458→7413 | (4,2), (2,6) |
| 7765→7786, 7765→7773 | 7764→7784, 7787→7785 | (2,4), (6,4) |

A single scalar time per destination including a fixed mirror delay
would preserve its ordering under any increasing time conversion per
row. At Q the fourth interval would have to be shorter than the
third, at BK longer. Both fail, even with onset errors below one
write. Absolute errors ≤10⁻⁵ per raw signed-setting mean give errors
≤10⁻⁵ on odd and mixed and ≤2·10⁻⁵ on even. A magnitude threshold
of 0.000025 separates all earlier zeros from these leading replies,
including the smallest odd coefficient 1/26244. These are precision
targets. The ports were selected on the registered chart. The held
test checks an implication of the scalar timing rule on these same
contacts. A directed edge samples an extended aperture. Interference
or a change of effective endpoint can change the first response
without changing spacetime.

From the repository root run
`python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_27/test_q_triangle.py`.
