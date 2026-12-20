# Which observer can predict the next four impulses?

**2a · Observer measurements.** Apply these rules to the
[reserved Level 2 panel](PANEL.md) of Unison Spindle and Loom
settlements. The earlier 384 preparations informed the choices
below including angular weights, addresses, windows and gains.
This specification follows the start of generation and precedes
access to the new measurements. The final law has not been found.

## Who knows what?

Use home 0 and homes 12, 14, 18, 35, 51 and 65. The latter are
all homes within three neighbour moves of 0 with no common
corner with it. Supply the layout of the seven instruments
beforehand. Each prediction uses four local active reports
only. A report contains the three closing readings c, the
opening averages o, the signed gains f and the three corner
reports. Use the three sides in face order. Change the
contact signs to put the home first. Compare active ordinals
across homes by convention. The targets need no common
physical time.

Number the first report zero. Forecast t through t+3 after
reading t−4 through t−1. Use t from 4 through T−5 where T
is the number of active reports. Repeat separately starting at
64 as in the [Universes test](https://github.com/muellerberndt/universes/blob/33eb4f306ca3cf9fb5b270214e5c09b7ddc2e588/home/PLAN.md).
Run the rule before learning whether a score will be
available. Score all complete windows and the retrospective
subset in which every receiving home recorded 11 to 11
on all twelve contacts. Include empty starts in the counts.
Combine windows across preparations. This measures a common
contrast and cannot establish the rank on every sphere.

## Orientation and weights

Write C for the corner-by-contact signed incidence of the
reported loops. Write E_i for the three rows selecting
home i's sides with its own sign. For circuit sizes m set

    F_i = −2 E_i Cᵀ diag(1/m).
    B_j = F_0 (−C Cᵀ) F_jᵀ.

Only the three incident corners have nonzero coefficients
in F_i. The two sides of each measured corner have opposite
signs. B couples adjacent circuits at the two instruments.
This is a fixed choice motivated by the local force. It
does not assign a physical distance. Set g at a corner to
(2 Im A − 3 Im B)/5 from the triplet and doublet traces.
The three loop impulses at a home are the row g F_iᵀ.

For the local prediction at 0 use the original rule

    −(sum c + f[−3] + 2 f[−2] + 3 f[−1])/256.

For each remote sender use the following row u with indices
relative to t. Let a be the three loop impulses at the sender.

    −(c[−4] + c[−3] + c[−2])/48
    −(o[−3] + o[−2] + o[−1])/96
    +(a[−1] − a[−4])/24
    −(sum f)/6.

Forecast from 0 to j with u_0 B_j. Forecast in the reverse
direction with u_j B_jᵀ. The combined outgoing forecast
retains six predictions and sums their gains. The incoming
forecast adds the six predictions before scoring the answer
at 0. Make no use of incoming messages during settlement.
The latter is an assessment of the six forecasts together
after delivery.

## Tests

Use the opening average at t+4 minus that at t and the four
signed gains, and separately the sum of the four loop impulses.
For each meter test reduction of total squared error relative
to zero. Also test zero rank and rank at most one for the
two-direction cross matrix. Use the plane orthogonal to
(1,1,1), with axes (1,−1,0)/√2 and (1,1,−2)/√6.
For a single receiving home pair the forecast on that plane
with the two measured components. For the six outgoing
predictions use the plane of u_0 and pair it with the sum
of the six outcomes multiplied on the right by B_jᵀ.

Condition on all contrasts, transfers and closing reports,
and for remote tests the senders' meter errors. Count every
receiver error once with its full weight from all overlapping
windows and instruments. Whiten both axes of the cross
matrix. Use the sum of the squared singular values against
four chi-square degrees, the smaller square against two.
Keep deficient axes unresolved. Use two-sided normal intervals
for gains and changes. Require both instruments independently
to clear the threshold in the stated direction for a joint
result. They share histories and give no extra replications.

* Local, outgoing and incoming, each with both starts and
  both selections, give 12 panels.
* Score the twelve directed pairs separately for all windows
  starting at 4.
* On the two combined remote panels starting at 4, unrestricted,
  project the sender row off an intercept, all seven homes'
  preceding four signed gains and all receiving homes'
  preceding four closing readings. Use ordinary least squares
  over windows with a relative singular cutoff of 10⁻¹⁰.
  For incoming use the summed forecast as the row. The same
  projection on outcomes gives the same cross sums. This is
  a partial correlation check after delivery.
* For the two combined remote panels starting at 4, unrestricted,
  compare the gain to reversing just the second component
  in each forecast's receiving plane. A positive difference
  favours the specified orientation.
* For each of the three main comparisons restrict to starts
  with at least 69 reports. Compare the coefficient of the
  forecast in the measured outcomes, pooled over t=4 through
  31, to that over all t from 64. Use the inner product
  divided by squared forecast norm, with no intercept. Require
  a positive earlier minus later difference on both meters
  for a decline. This concerns the chosen forecasts and
  windows. It does not measure expansion.

The 26 panels at six tests each, four orientation comparisons
and six coefficient differences have 166 tests. Allow 0.0001
per test for a total of 0.0166. Do not select by the result.

**2b · Scope.** A prediction outside home 0 need not imply
that the report travelled from 0. Test independent changes of
source separately. Even two resolved directions leave a
surface description possible.
