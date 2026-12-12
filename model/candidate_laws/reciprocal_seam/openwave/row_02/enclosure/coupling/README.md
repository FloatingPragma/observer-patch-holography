# Can the interaction alone measure the stationary electrical cost?

**Yes, with a visitor reaching the centre.** The mixed readings recover **1/12** after the booking and **1/9** before it. An outside receiver that leaves the central charge untouched misses the entire three-link contribution after booking. The material energy stays unresolved.

[Readings](readings.json) · [Calculation](read.py) · [Collider check](check.mjs) · [Independent tests](test_coupling.py) · [Four-placement comparison](../pair/RADIAL.md)

## What the two arms measure

Use the [ten owners](../pair/README.md) around 1553777120. Omit 155377 below. In the main comparison hold the 6928–6931 exchange forward. The lower at 7120 now has three colour neighbours. For the blank start instead with neutral uppers at 7120, 7123, 7040 and 6931 and apply the same booking. Keep every other stock, including the other lower at 7122. Supply balanced stationary gradients and the common c5 fluctuations. These are simulated preparations. The blank keeps all ten loads.

On fresh copies exchange the ends of each listed path by moving forward and then reversing all but the last swap. Intermediate labels return. Park the field during bookings. With the [two-exit clock](../clocks/README.md) compare doing this transposition before or after one free record. Read the exchanged fractions x and y at the two analyser settings. The phase is arg[(1−2x) + i(1−2y)]. The overlap magnitude exceeds 0.9. No intermediate order mark is retained.

**Calibration on separate copies.** Before the booking exchange 7120 and 7123 or leave them alone. One free record later 7122 reads a field change of −4/9 toward 7041. A visitor there writes +4 and the clock phases are −1/243 and −1/27. Their difference equals −2γ times −16/9, giving γ = 1/108. This calibrates the declared electric factor on this apparatus. Conversion to work uses h = 1/3 under [c2–c6](../../../../SPEC.md#declared-construction).

For path vector u, length L and signed write d, the phase is −γ(2d E·u + d²L). Remove the visitor's own cost on **each** arm and subtract the blank. The result J is the mixed term per unit write, g·u for the stationary field difference g. Each row uses two phase readings, each resolved by two exit fractions. The decoder receives the path, writes, calibration and exit readings. It needs no total work.

| Path | Writes, active and blank | J | Weight |
|---|---|---:|---:|
| 7120–7123–7122–7134 | +4, +1 | −1 | −3 |
| 7123–7122 | −4, −3 | 0 | 1 |
| 7040–7120–7123–7122 | −4, −3 | 0 | 1 |
| 6928–7120–7123–7122 | −4, −3 | 0 | 1 |
| 7122–7134 | +4, +4 | 0 | 3 |

The weighted paths have the measured charge differences as their outward sums. Since g is a gradient, its product with their sum equals ‖g‖². Therefore the weighted sum of J divided by 36 gives **1/12**. The target quantity is the squared field difference. A difference of total costs can include a background term.

## Controls and scope

* Before the booking extend the fourth path back to 6931. Its reading becomes +1. The first path alone still reads −1 and would miss the increase to 1/9. A closed turn adding four units of circulation to both booked arms changes the central phases from (−10/27, −1/36) to (−26/27, −19/108). All mixed readings repeat.
* Reversing a path reverses both u and d. The same swap phase then gives the opposite oriented drop. For the booked star g = −Dᵀe₇₁₂₀, where D takes outward sums. Thus J = −(Du)₇₁₂₀. Passing through the centre without changing its charge gives zero.
* Two material assignments from the [radial control](../pair/RADIAL.md) give the same 5/6 for the ten singles. Every swap preserves both assignments. The lower alone costs zero or 1/3 in addition to the electrical contribution. Neither the reference nor the interaction supplies an independent price against vacancy.

## Two disjoint observers

For sharp launch a and receiver write b the Collider's stationary interaction is J = (Pa)·(Pb), where P projects onto gradients. Its added receiver phase rate in our clock orientation is −J/54. On separate copies read the electric difference from idle at the receiving seam weighted by its calibrated write. Exchange the sender and receiver roles. With either orientation the same sequence z appears. The tested cross responses see at most one moving eigenvalue λ. Thus with c = 2 − λ/9 the stationary reading is (z₂ − c z₁ + z₀)/(2 − c). The next reading checks this inference.

| Launch | Receiver | λ | J | Added phase rate |
|---|---|---:|---:|---:|
| 7120→6928 | 7122→7041 | 6 | 0 | 0 |
| 7120→7123 | 7122→7041 | 6 | −8/3 | 4/81 |
| 664→688 | 666→689 | 7 | −3/7 | 1/126 |
| 664→667 | 666→689 | 7 | +3/7 | −1/126 |

The first two use the pre-booking chart. The last two use the [three hexagons around 1553752664](../../light_balance/README.md), omitting 1553752. The same +3 launch in two directions gives opposite signs at the same receiver. These comparisons test a coupling and its orientation. They leave the absolute material term free.

## Replay

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The first command checks the archived contacts and 51 sharp replays through Collider. Omit the path for saved inputs alone. The coherent split and phase predictions are calculations, with no sampled counts. The optional [numerical comparison](collider.py) runs the local Collider study in `science/pair_coupling` when available. It checks the interaction against the Poisson solve and the Green function independently. Its finite-aperture adapter adds one uncoupled zero column for the sphere solver's discarded null mode.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.coupling
python3 -B -W error -m "$m.read" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_coupling"
python3 -B -W error -m "$m.collider" ../large-defect-collider
~~~
