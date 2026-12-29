# Can one register receive both tasks and the entire signed change?

**No, for any of the 36 charged starts on this meter.** The
[paired releases](README.md) attain a radius of one working contact.
They place both tasks at X and leave signed changes at X and Y.
Here we exclude radius zero for arbitrarily long flights, allowing
every opening hand and any number of extra single residents.
This is a finite result about level-indexed repair v0.1. The final law
remains open.

## 1 · What is excluded

Use the [calibrated profile](../../particle_identification/charge/README.md)
on the complete Level 202 chart. Compare against one resident at W and
zero or one at each other working register. Give W two grants and allow
ordinary repair with no further funding. Only W has an initial signed
change, \(2q_W\ne0\) modulo three. Test any nonempty paid prefix that
ends with two payable tasks together at R. Include R = W.

The total number of units above the first resident cannot increase.
A payment to a vacancy or collector would decrease it. So neither has
happened. Every visited station was occupied and only R is above its
baseline. Write \(a_{uv}\) for the number of tickets from u to v.
Let \(D_u\) and \(I_u\) be the total outgoing and incoming counts.
One location holding the full sign requires

\[
 I_u-D_u=2([u=R]-[u=W]),\qquad
 2q_W[u=W]+q_u I_u-\sum_v q_v a_{uv}
 \equiv 2q_W[u=R] \pmod 3 .
\]

This tests the signed change at each station. Offsetting changes elsewhere
would fail. Each row of three outgoing counts is a cyclic prefix from some
starting door. Every neighbour of W has zero coefficient. Substitution at
W gives \(D_W=3n\), \(n\ge1\), so W paid each door exactly \(n\) times.

## Why the two-walk bound holds

The [one-unit proof](../../particle_identification/charge/transfer/second/extension/MEETING.md)
uses an imbalance of at most one across a contact. A second unit could
use the same door before the first returns. To allow for that, keep the
ordered stack of paid tickets at each payer. This is a count argument
and does not assign physical identities to the units.

1. For a payer other than R, its last ticket goes either to R or to a
   payer whose last departure is later. The recipient must pay again to
   finish with just its resident. In a simultaneous batch, the new receipt
   can fund only a later issue. Thus the last exits lead to R.
2. Starting at W take the next unused ticket at each visit until stuck.
   If W differs from R, the surplus of outgoing over incoming tickets is
   two at W, minus two at R and zero elsewhere. The walk can stop only
   at R. Repeat from W with the remaining imbalance of one. If W equals
   R, take a single closed walk. In either case all remaining counts
   balance and R has no unused departure. Any payer with tickets left
   would have its last exit left. Following those exits would force an
   unused departure at R, a contradiction.
3. Each of the at most two walks respects the cyclic door order. Between
   consecutive uses of a directed edge by one walk the reverse must
   occur. Starting with that edge, the third return to its payer must
   precede a fourth departure. Through that return no directed edge can
   repeat. The first repetition elsewhere would need a fourth arrival
   and thus an earlier repeated edge. The three returns therefore use
   all incoming sides, including the reverse. The same argument applies
   if the walk stops sooner.

Hence \(|a_{uv}-a_{vu}|\le2\). Also every directed count is at most
\(n\). In the actual service a first excess over this bound away from W
would require at least \(3n+1\) issues and therefore an earlier excess
among its three incoming counts. Along a shortest route of \(d\) contacts
from W to a collector, the first forward count is \(n\). The next drops
by at most three, two across the incoming edge and one around the
paying doors. The last count is zero. Thus \(n\le3(d-1)\).

## The finite check and a control that can pass

The [count solver](../../particle_identification/charge/transfer/second/extension/reunion.py)
uses the same constraints as for one unit, with the two-unit imbalance,
total and contact bound above. For each register it lists every local
row meeting the equations, the cap and the three-door rule. Neighbours
must agree on both directed counts of their common edge. The solver
propagates exclusions and branches on surviving ties. It tests the 85
possible reporters and two additional layers, 148 registers. The outside
contacts can carry traffic. Only a physical collector forces zero counts.

| Directed upper bound | 0 | 6 | 12 | 18 | 24 | 30 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Starts | 3 | 6 | 9 | 6 | 9 | 3 |

No pair of start and target survives, out of \(36\cdot85=3060\).
The [control](bound.py) pins the twelve measured tickets on each
of the six guides under both priorities and frees the sign equations
at X and Y. Every one passes. Keeping only X free or deleting Y's
last ticket fails every time.

The bound needs both tasks still available. Absorbing one at a vacancy
allows the other to reach X with the whole sign, as the N control shows.
Distributed sources, different meters and other laws require their own
tests. Run `python -IBS bound.py` for the exclusion and controls.
