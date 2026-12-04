# What changing sphere level predicts

Level 202 is the fixed, reverse-engineered OPH premise for our universe.
The smaller Reciprocal Seam spheres are tests of the instrument and of the
relation between level and the vacuum rate. They are not models of our
universe or substitutes for Level 202 observer records. This programme does
not try to derive why our universe has Level 202. In a benchmark, disclose
that the level is supplied and keep its calibration data separate from tests
of predictions made at that fixed setting.

## An exact implication, with an observer test

The carrier has $N_L=20\,4^L$ cells. Let $a_L$ be the *independently
calibrated proper area per cell*. On the four-dimensional expanding de Sitter
branch, identify $N_L a_L$ with the physical horizon area $A_H$ of the
observer whose clock is being read. The branch gives $H_L^2 A_H=4\pi c^2$.
The [Lean proof](LevelScaling.lean) therefore gives

$$
 2^L H_L\frac{\sqrt{a_L}}{c}=\sqrt{\frac{\pi}{5}}.
$$

If levels share the same $a_L$ and calibrated speed $c$, one extra level
halves the vacuum expansion rate and quarters both $\Lambda$ and the
relative acceleration of freely falling vacuum observers. More generally,
in the same units for $c$,
$H_{L+k}/H_L=2^{-k}\sqrt{a_L/a_{L+k}}$.
The common-area premise means more physical cells, not subdividing a
fixed proper area into smaller cells. This says nothing about the net
expansion rate unless the observers also establish the matter, radiation
and curvature contributions on the compared branch.

For a round light-signal region lasting $T$ on the central proper clock,
let $W_L(T)$ be the independently surveyed maximal cross-section area.
The static de Sitter readout gives

$$
 Q_L$T$=\frac{W_L(2T)}{W_L$T$}
       =\frac{4}{[1+\tanh^2(H_L T/2)]^2}, \qquad
 Q_{L+k}(2^kT)=Q_L$T$.
$$

The first ratio cancels any common positive area conversion on one
preparation. The second needs independently compared proper durations,
but not an SI second. For a positive finite horizon, $1<Q<4$ and
$H_LT=2\,\operatorname{artanh}\sqrt{2/\sqrt Q-1}$. If $Q=4$ within
the uncertainty, the reading can be flat or too short to resolve curvature.
Even exact agreement of the rate *ratios* permits a constant unknown
multiple between the physical horizon area and the screen area. To infer
the absolute $\Lambda$, independently compare $A_H/a_L$ with $N_L$.
Do not use the census to calibrate the ruler used to test that equality.

## Same-law comparison and held-out records

1. Qualify the smallest prompt-ranging and area readout locally. Record the
   emitter and receiver clock events, turnaround, bearings, and cross
   ranges on identified round sections. Check a held-out direction and a
   return, a static flat comparison, and a static signal with changing
   forwarding delay. Decompose elapsed time into independently identified
   flight and service before interpreting a return as optical travel. A
   port, load, receipt count or journal version is not the area or clock.
2. Use the same qualified protocol on complete Levels 8 and 10
   and hold Level 13 out. On a preselected central clock at each level,
   survey $W(T),W(2T),W(4T)$. Infer the horizon using the first two
   surveyed areas and hold out the third. Use the first level's ratio to
   predict the readout at the next level before inspecting it, then test the
   Level 13 prediction without a new scale fit. Under common cell
   calibration, the rate ratio is $32:8:1$ and the proper horizon area
   ratio is $1:16:1024$. Match durations in the ratio $1:4:32$.
   For sensitivity planning only, at $H_8 T=0.9$ the matched readings
   have $W(2T)/W(T)\approx2.88251$ and $W(4T)/W(T)\approx5.03622$
   versus 4 and 16 in flat space. At the original shorter duration on
   Level 10, the same prediction instead gives $W(2T)/W(T)\approx3.90146$.
   Fix the clock and area calibrations before those comparisons.
3. Require an exact transport implication or overlapping physical readout
   on Level 202 before crediting it there. In the existing Level
   201-to-202 matched disk, all 327 gateway incidences match. Changing
   only the slot order changes the recorded ingress for 16 of 85 nonlocal
   origins, even though arrival depth agrees. The comparison checks local
   wiring. It does not transport the clock, metric, or horizon readout.
   The held-out test can distinguish a violated rate law, a failed horizon
   identification, and an insensitive instrument only to the extent that
   the calibration and control comparisons fix those alternatives.

The timing of receipt saturation does follow a tempting false positive.
On Levels 8, 10 and 13 the centres seal at $6\,2^L$ journal versions,
making the inverse times proportional to $2^{-L}$. A fixed enrolled
network reproduces that timing. It is a comparison of how long the
observers took to learn reports, not of how fast separated beacons recede.
The existing same-law two-level clock/echo bounds allow zero scale change.

## Why another large slice is not the next experiment

The latest electric and flux release is `20261203-electric-seams-v1`.
The current large runner samples first receipts, material, and electric
records. A larger run using that reader still cannot identify the proper
horizon area. Even with a not-yet-established Planck-duration pulse,
observer 0's 7,904-round window corresponds to
$H_{202}\Delta\tau\simeq7.63\times10^{-58}$ for the vacuum branch.
A direct one-percent vacuum length change would take about
$1.03\times10^{59}$ such proper-clock pulses. This does not estimate
matter-era or inflationary expansion. No new AWS run until a bounded test
establishes a discriminating readout and sets an acquisition budget
outside the existing certified data.

| Latest archive preparation | Manifest SHA-256 |
| --- | --- |
| Level 8 | `9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce` |
| Level 10 | `e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b` |
| Level 13 | `33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45` |
| Level 202, radius 3,000 | `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` |
| Level 202, radius 7,904 | `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` |

The table identifies existing records, not new proper-area measurements.
[Archive guide](../../RUNS.md) · [Receipt scaling](../../cosmology/sphere_scale.md)
· [Two-level echo bounds](comoving_echo/README.md)
· [Native parent–child comparison](../../refined_patch/README.md#comparing-the-level-202-centre-with-its-level-201-parent)
· [Existing clock and area controls](waist_test/README.md).

From the repository root, verify the finite implications with

```sh
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/LevelScaling.lean)
```
