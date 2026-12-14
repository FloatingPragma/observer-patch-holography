# Did the pulse travel farther or wait at the mirror?

**One extra electric reading distinguishes two counts spent at a mirror from two extra counts of travel.** The clock, the first six electric differences and the first returning flux agree. On this chart the test locates a single remote reply even with unknown signed gain and response history. Changing one link defeats the inference.

**[Several replies can now be separated](aperture_paths.md).** Additional measurements distinguish five specified writers and predict a direction-sensitive reading by 697.

[Replay](optical_control.py) · [Exact readings](optical_control.json) · [Four-arm checks](test_optical_control.py) · [Original leading-edge ambiguity](rim_bearing.md#a-test-without-any-step-angle)

## 2a · The records at one aperture

Use the same Level 3 [field release](front_ruler.md) with matter held, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are simulated follow-ups. Observer 676 launches ±.1 in potential at face 251. Read raw flux P there. Observer 699 reads X = q₂₅₇ − q₂₅₁ on seam 959 and Y = q₂₃₆ − q₂₅₁ on 956. Use the calibrated signs, units divided by √18 and aligned local records, one per field step since launch. Each entry is (enabled₊ − enabled₋ − disabled₊ + disabled₋)/.2 on fresh terminal copies with all outcomes kept. The signed means remove any common background in the linear experiment. The tests repeat both relative signs of the [two dipoles](front_ruler.md#a-source-the-same-observer-resolves).

A supplied mirror adds its raw flux times the gain to its own potential after each step, optionally storing the tap for two additional steps. Waiting leaves the field active throughout. This is linear feedback on the means. The controller can do work.

| Mirror face | Wait | Gain | P₂, P₃, Y₃ | X₃ | P₄ | Y₄ |
|---|---:|---:|---|---:|---:|---:|
| 257 | 2 | 1/81 | 0,0,0 | 1/243 | 1/729 | 0 |
| 255 | 0 | 1 | 0,0,0 | 1/243 | 1/729 | 1/2187 |
| 256 | 0 | 1 | 0,0,0 | 2/243 | 4/729 | −2/2187 |

The **same** count-four stop that already gives the flux suffices. Toward 255 and 257 the leading electric signal at count three enters only via 257. One step later a second route 255–232–236 adds to Y. Removing only spring 888 between 232 and 236 makes the 255 row identical to the delayed 257 row on all six readings.

## Why another single reply cannot imitate the first two rows

Allow any one remote face j to add arbitrary signed mean contrasts mₙ in potential after step n. Require no response to the sign until the first field contact with the pulse. Use the unchanged field action, so any earlier writes common to both signs cancel. At distance d in the face graph the first possible launch-dependent tap is at d. A tap reaches a neighbour through one flux update and then potential update per edge. Therefore X₃ can only come from d ≤ 2. This covers the whole 395-face chart.

* For d = 1 and j other than 257, X₃ = A P₂ + B P₃ with |A|+|B| < 1. Indeed if a,b are the flux responses after one and two steps from a unit tap, P₂ = a m₁ and P₃ = b m₁ + a m₂. Here a is positive. Solve these equations and apply the two electric responses. The receipt gives the exact coefficients for all four possibilities.
* At 257, Y₄ = P₂/162. A unit tap gives Y = 0,0,0,1/486 at lags 0 through 3 and P = 1/3 at lag one. Zero P₂ and P₃ force m₁ = m₂ = 0. Thus the observed X₃ comes from m₃. The mirror could first have responded at one.
* At d = 2 only 232, 255 and 256 reach 257 in one step. X₃ = m₂/9. At 232, Y₃ = X₃. At 255 or 256, Y₃ = 0 and Y₄ = ±X₃/9 respectively. A later tap cannot contribute to Y₄. From 255 there are two shortest routes to 236 and one to 251. From 256 these multiplicities reverse. Each route contributes m₂/81.

At 10⁻⁸ absolute error per raw mean the contrasts have error at most δ = 2 × 10⁻⁷. Even allowing 2δ per coordinate between two explanations, the competing Y₄ predictions differ by 1/2187, above 2δ(1 + 1/9 + 1/162). The X₃ and Y₃ exclusions have still larger margins. These are required resolutions. Tiny earlier taps could remain unresolved.

## 2b · What the common history establishes

The two observers can infer the earliest field travel budget and excess response latency in continuing counts for this single-face apparatus. Storage, cancellation and insensitive electronics at 257 can all delay the first visible reply. Only the supplied control identifies storage. The result assumes the calibrated local action, signed electric axes, launch and timing alignment. Multiple transmitters, a changed medium or a different coupling require new checks. This identifies no proper distance, light speed, gravitational delay or bending. In particular, the sign of Y₄ tests a difference of path multiplicities, without assigning a sky angle.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.optical_control"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_optical_control"
~~~
