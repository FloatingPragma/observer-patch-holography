# OW-21 · Does each optical ruler see the other pattern contract?

**Yes in the long-wave comparison.** Two teams use separate free waves
as clocks and rulers. At period 1024 their measured relative speed is
.599988 in optical units. Each reports a shorter longitudinal spacing
for the other's interference pattern. The ratios are .800004 and
.800158. The prediction from the speed alone is .800009.

[Phase records](fringes.json) · [Reader](fringes.py) ·
[Independent dispersion check](test_fringes.py) ·
[Registered field comparison](../../../reciprocal_seam/openwave/row_21/signal_order/PHASE_FRAME.md)

## 2a · Which records define the clocks and the target?

Use the unchanged [v4 field branch](../../SPEC.md#what-stays-fixed).
The parent [camera calibration](../../../reciprocal_seam/openwave/row_29/spatial_carrier.py)
checks the Level 202 r7904 stencil on release `20261203-electric-seams-v1`,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Repeat that regular neighbourhood periodically. The simulated trials
supply a regular array, matching of field records, a common phase
standard and signed Fourier projections over the array. They use no
material velocity input. The trial follows the moving-frame team's
method of keeping the frame and test pulses separate. Here both use
the measured planar stencil. No bulk clock or normal direction is
imported from the surface reconstruction.

At each winding (u,v), prepare two copies with the rounded sine and
cosine [charge circuits](../../../reciprocal_seam/openwave/row_21/signal_order/phase_frame.py).
After release keep only the free update. Project the pair of magnetic
readings on the resolved spatial harmonic. The measured first two
nonzero readings give cos θ = Z₂/(2 Z₁). Form the directional
complex report (Zₙ₊₁−exp(iθ)Zₙ)/Z₁. A station at longitudinal
address x uses the translate (x,−x/2). At stops (n,x)=(0,0),(0,2),(1,0)
read the phase differences per write and per longitudinal step. Both
are on the principal branch. Withhold (N/4,N/16).

* L uses (2,0) and (−2,0). R uses (4,0) and (−1,0). For either pair
  the negative half-sum of phase changes defines clock advance and
  the half-difference defines ruler advance. The geometric mean of the
  two absolute axial windings is two in each. This supplies equal
  reference units. Each team assigns time to an event by its own
  phase comparison. The shared write addresses identify the events.
* The two **held patterns** are beat phases between (3,2) and (−1,2),
  and between (15,8) and (5,8). These four waves enter neither clock.
  At fixed time in each team's chart, divide 2π by the absolute spatial
  phase slope to obtain the fringe spacing. The first pattern is at
  rest for L. The second approaches rest for R, with residual speed
  .000330 at period 1024.

## 2b · Predict an unused reading

Let M transform differentials (dT,dX) of L into those of R, obtained
by composing the two measured phase maps. The R origin has dX_R=0,
so β=−M₂₁/M₂₂. Predict the other team's spacing divided by the rest
spacing as D=√(1−β²). For a pattern with rest spatial slope k, the
held phase is predicted from **the other team's** readings by
k(X±βT)/D. Use plus to recover the L pattern from R and minus for
the reverse. Compare complex phases on the unit circle. The control
keeps the speed but omits division by D.

| Period | L pattern seen by R | R pattern seen by L | Held error L, R | Without contraction L, R |
|---:|---:|---:|---:|---:|
| 128 | .800282 | .810140 | .00195, .10606 | .31348, .00348 |
| 256 | .800070 | .802531 | .00049, .02652 | .31302, .07651 |
| 512 | .800018 | .800633 | .00012, .00663 | .31291, .09648 |
| 1024 | .800004 | .800158 | .00003, .00166 | .31288, .10147 |

The second coarse pattern actually favours the control. Both favour
contraction from period 256 on these trials. On the finest array the
combined phase prediction and reading uncertainty must be below .049
in chord units to preserve the comparison. These are calculated
means. A common-time assignment matched to the R origin changes the
first inferred ratio to 1.25 and leaves the second at .8.

For a check independent of phase fitting, the six-neighbour update
gives sin²(θ/2) = [3−cos(au)−cos(av)−cos(a(u−v))]/18 with a=2π/N.
In the limit the optical frequency in axial units is √(u²−uv+v²).
The clock rows approach (5/4,−3/4), (−3/4,5/4) relative to L.
The second beat has limiting frequencies 13 and 7 and axial wave
numbers 11 and 1. Hence its speed approaches 6/10, and each
contraction tends to 4/5. The finite test uses the propagated fields.

**Local Partial, expected 🚧.** Contraction of prepared optical
patterns answers part of the [criterion](../../../../evaluation/EVIDENCE.md#ow-21).
The array and clock convention are declared. This leaves free material
contraction, frame independence and a common physical speed limit
open. The [released return](../row_29/README.md) resolves a sharp
front in face steps on a different chart. Equating that speed to the
long-wave calibration needs its own proof.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_21.fringes`.
