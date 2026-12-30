# Which sphere can the observers distinguish in five receipts?

On two complete spheres, each group of eight observers could tell
Level 4 from Level 5 by the inlets of their first three receipts.
Remove two units in the right places and **all sixteen** observers
can agree through receipt four on exactly the same inlets at both
levels. Receipt five suffices for either group alone.

This tests [level-indexed repair v0.1](../../../../../SPEC.md).
The final law remains open. The signal comes from the placement of
collectors. [The work at W](SIZE.md) stays the same on the much
larger matched charts. Neither result calibrates proper time.

## 2a and 2b · Reports on the complete spheres

Use the [eight channels](SIZE_PLAN.md) in the given order.
On face $f$ the station T in row $j$ has number $2f4^L+t$, where
$t$ is its offset in the table. The first group listens across
T's side zero. The second listens across side one except for
channel 7, where it uses side two. There are sixteen distinct
listeners. The preparation supplies these roles.

Keep the inlet numbers on each listener's own receipts. Set aside
the payer names, payloads, issues and absolute addresses. Each group
lists the channels where fewer than three inlets appeared. Report a
unique channel or retain the tie. When comparing groups, intersect
their lists. Each matched payer's issues independently check the
receipts and payloads. Those checks use the geometry and are kept
out of the prediction.

[First plan](CREDITS_PLAN.md) · [Books](credit_words.json) ·
[Reader and acquisition](credits.py). Each sphere has $20\cdot4^L$
homes and two lanes per home. Use placement 1, all five source masks,
seeds 1477 and 1478 and both inlet priorities. Settle the whole
sphere without any later admissions. The ordinary opening starts
each worker with four units. For the single shortage take one from
T in channel 1. The last control starts every worker with three.

| First three receipts | Groups correct out of 16 | Joint answers correct out of 8 |
| --- | ---: | ---: |
| Ordinary | 16 | 8 |
| Single shortage | 12 | 8 |
| Three throughout | 1 | 5 |

Every other answer was ambiguous. In the ordinary runs the first
two receipts always had different inlets. At three, 1301 and 1311
reported a repeat at Level 4, and 4387 and 4389 at Level 5.

[Second plan](FIFTH_PLAN.md) · [Fresh books](fifth_words.json) ·
[Reader and acquisition](fifth.py). With seeds 1479 and 1480 and
ascending priority, take one unit each from 1476 and 2242 at Level 4,
setting their hands to 1 and 0. At Level 5 use 4466 and 4380 with
hands 0 and 2. Each group on either seed then read these inlet codes.

| Level | Channel 4 | Channel 5 | Each other channel |
| --- | --- | --- | --- |
| 4 | 34343 | 34345 | 34534 |
| 5 | 34345 | 34343 | 34534 |

Thus even the full ordered inlet prefixes of length four cannot
distinguish the two levels in this family. Each single change alone
gave a unique joint answer at three, eight times in eight. With
three units throughout and both priorities, only two of eight joint
answers were unique at three. All eight were correct at four.
No uniform guarantee for that opening follows from these seeds.

The first 24 settings and the next 28 each ran in both traversal
orders. The two traversals gave identical prefixes at listeners and
payers in each setting. These are replay checks on 52 settings.

## 1 · Why the fifth receipt suffices

Take any complete level $L\ge4$ with the collector and protected
home recipe above. Allow any initial hands and inlet priority.
Start each worker at four, removing at most two units anywhere,
possibly together. Assume ordinary alternating service to settlement.

In each group, only the listener in row $L\bmod8$ has two working
neighbours. The others have three. Each working neighbour of a
listener itself has at least two working neighbours. The
[finite check](floor.py) verifies this at Levels 4 through 19.
From 12 up, apply the [contact argument](SIZE.md) to all 463
stations within six contacts of the listeners on the Level 202
chart. Inserting a corner child preserves contacts, the protected
source homes stay outside this chart, and $4^8=1\pmod{257}$.
The eight levels from 12 to 19 cover the repetitions.

* A full sender pays through each door once on its first eligible
  visit. All senders into one listener belong to the same lane.
  With one missing unit at most one sender can omit a single door.
  This can mislead at most one listener. Both groups must retain
  the true channel, so their intersection is exact at receipt three.
* With two units missing, a sender starting at two gets at least two
  payments from fully funded neighbours before its second visit.
  A sender starting at three has at least one such neighbour.
  Either way it can complete its first three payments by that visit.
  A door still owed after the first visit lies among the next
  payments because the hand turns cyclically. The other two senders
  can each pay a given listener at most twice by then. Its third
  working inlet must appear by receipt five.

To use that argument every listener must actually have five receipts.
A worker keeps its last unit. With deficit $d_u$ it therefore issues
exactly $3-d_u$ plus its total receipts by settlement. Every block
of three issues pays each neighbour once. With sums over working
neighbours, lower bounds on issues follow by induction.

$$
F_0(u)=3-d_u,\qquad
F_{j+1}(u)=3-d_u+\sum_{v\sim u}\lfloor F_j(v)/3\rfloor.
$$

The listener receives at least $\sum_{v\sim u}\lfloor F_j(v)/3\rfloor$.
Use $j=5$ for two neighbours and $j=3$ for three. Only the local
contacts above enter. The bound decreases weakly as deficits grow,
so placing both losses inside the neighbourhood covers fewer or
more distant losses too. Over 159,046 placements with repetition
at 256 listeners across the sixteen levels the minimum bound is
five. This proves sufficiency. The two openings in the table prove
necessity for this inlet comparison in the worst case.

Run `python -IBS credits.py`, `python -IBS fifth.py` and
`python -IBS floor.py` here. To reacquire the books in the scientific
environment use `python -IB credits.py --native` and
`python -IB fifth.py --native`.
