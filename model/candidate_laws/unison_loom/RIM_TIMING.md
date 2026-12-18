# What can D's clock decide?

**2a · A late departure limits the time available on one
clock.** Keeping the [one-bit assignment](RIM_RANGE.md)
and fixed comoving positions, direct matching of proper
and modular time fares poorly under the calibrated hand
model. The most restrictive comparisons have little power.
The [growing and fixed examples](RIM_GROWTH.md) agree exactly
on the same calibrated probabilities once the positions
are allowed to move.

[Earlier reports](rim_range.json) · [Later readings on the same pair](rim_pairs.json)
· [Stationary placements](rim_static.json) · [Checks](test_rim_range.py)

## From a later contact to elapsed time

Normalize remaining conformal distance at D's early report
to one. Place D at the origin of its flat expanding de Sitter
chart. At elapsed proper time u in horizon light times this
distance is \(e^{-u}\). If n later crossings of the same
distance d must fit, positive time after the final reception
requires

\[
 n\sqrt{k/B}\le n d < e^{-u},\qquad
 u<\ln(\sqrt{B/k}/n).
\]

For k = 1, B = 188.23918 and one or two crossings the limits
are 2.61886 and 1.92571. Use only times on D from the early
report to the last label before the outgoing choice. The
return requires a separate later reading on D. There is no
clock subtraction across homes.

[Direct modular matching](MODULAR_CLOCK.md) converts these
durations to phase by multiplying by \(\ln3/(2\pi)\).
At each D select complete nonoverlapping hand intervals
between resets and triggers, starting at or after the early
report and ending by the departure bound. Follow the signs
through local version 52 or earlier stop. Their readout
can be elsewhere. The sum of the nonnegative phases on
one origin is at most the converted limit. No regular
phase increment is required of the constrained model.

## Recorded signs and controls

[Select](rim_pairs.py) a later choice at D read at C at
the next meeting. For two crossings require another at
C read at D. Leave two labels between choices. Use the
largest available time interval per D and settlement,
then the earliest initial label, partner address and seam.
The early choice always rejoins. The later choice either
rejoins in isolation or allows further gains to change,
with both branches reaching the next meeting.

L is the log likelihood at the frozen L1 calibration
minus an upper bound on the best likelihood in the
constrained family, in natural units. Larger positive
values favour the frozen prediction. The column headed
Either allows an independent phase direction per sign.
The final column counts selected origins exceeding the
time allowance under **a separate calibration** of one
Planck time per active write, \(u=0.1551698\) per write.

| Later evidence | Legs | Sequences | Origins | Signs | L | Either | Planck convention |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Isolated | 1 | 251 | 122 | 246 | 9.85 | 2.32 | 74 |
| Isolated | 2 | 36 | 22 | 39 | 0.13 | −0.71 | 11 |
| Further changes allowed | 1 | 2,523 | 365 | 779 | 33.99 | 15.08 | 238 |
| Further changes allowed | 2 | 6,044 | 252 | 485 | 25.74 | 16.18 | 148 |

In the last row L by settlement is 19.48, −0.19, 8.68
and −2.24. Allowing half a bit gives 21.73 in aggregate.
Keeping only signs that require no evolved link leaves
11 signs in that row and none for the isolated return.
Those controls are inconclusive.

For comparison, [require every parent reference](rim_range.py)
to transmit a fresh result. Select the earliest report per D.
With h edges to the other home use departure label \(T-nh\).
For two legs the neighbouring comparison gives L = 78.14
on 1,537 signs. The four-home comparison gives 11.03 on
353 signs. Without evolved links only 26 and 5 signs
respectively remain and both comparisons are inconclusive.

### How to check the bound

Condition on the [measured settings and instrument](CLOCK_FIT.md).
The probability of the recorded sign is
\(A+\operatorname{Re}(C e^{-i\phi})\) with the sign
absorbed into A and C. Split the phase allowance into 128
equal cells. On each closed cell take the larger endpoint
probability and include the exact peak if it lies inside.
Charge the index of the cell starting at zero. A final
endpoint costs at most 127. Rounding all costs down keeps
every legal continuous assignment within 128. Maximize
the sum of log probabilities by dynamic programming per
origin. The saved results include a looser bound with a
separate full allowance per sign and ages of two or more
as a separate sample.

An [independent calculation](test_rim_range.py) uses a
Lipschitz envelope for the probabilities on 512 intervals
and an upper bound on summed log likelihood for every
nonnegative multiplier of the total phase constraint.
These are floating point checks. For a fixed conditional
comparison under any member of the constrained family,
the probability of L at least x is bounded by \(e^{-x}\)
by the likelihood ratio inequality. These retrospective
panels overlap. There is no correction for selecting
comparisons across the research programme.

## 2b · A stationary placement with 0 at the centre

[Assign groups](rim_static.py) so every pair of neighbours
has different groups. Repeat including all four-home end
pairs. Place the groups near a regular tetrahedron or
triangle of edge 0.0735, with 0 at the origin and a
displacement of \(10^{-4}i/320\) along one axis for
address i. Keep each home at fixed areal position x.
In de Sitter this requires acceleration away from the
central geodesic's location to be counteracted. The
proper clock rate relative to 0 is \(q_i=\sqrt{1-|x_i|^2}\).

All tested areal radii exceed 0.07341. The largest optical
distance is below 0.07374. Allow one such delay per ordered
contact layer (11 to 15), 23 consent exchanges and two
additional exchanges. The allowance leaves at least 0.0552
in a period of 3.00455 at 0. This is a kinematic budget
with assumed communication and processing costs.

On common static time slices the phase forecast for
an interval of a writes is \(a\theta q_i\) at its origin.
Use \(q_i=1\) in the flat control. The log score below
is de Sitter minus flat over 7,425 signs. The expected
loss under the flat forecast is the summed Bernoulli
relative entropy. The last column uses only 747 signs
from the first write or hands without a crossing.

| Tested pairs | Shape | Log score difference | Expected loss | Restricted difference |
| --- | --- | ---: | ---: | ---: |
| Neighbours | Tetrahedron | +0.21724 | 0.06594 | −0.00366 |
| Neighbours | Triangle | −0.00390 | 0.05817 | −0.02208 |
| Also four-home ends | Tetrahedron | −0.00797 | 0.06527 | −0.00311 |
| Also four-home ends | Triangle | +0.13555 | 0.05780 | −0.00312 |

The clock readings give little separation even at fixed
placements. Moving the coordinate centre off the network
allows the [exact agreement](RIM_GROWTH.md) on all these
clock forecasts. Neither placement explains the origin of
the distances, the metric or the lapse.
