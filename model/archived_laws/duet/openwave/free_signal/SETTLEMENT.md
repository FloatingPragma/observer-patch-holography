# The probe pair settles even if the early detector misses

**Either home 6 or home 15 can recover whether the two opening signs
agreed from two late face readings.** For $d_f=c_f^\mathsf T e$ in
Duet's stored orientations, 6 forms $d_{11}d_5$ and 15 forms $d_9d_4$.
Each answer is 1 exactly when $s=t$. This works for every terminal
field reachable in the experiment. The two products can differ when
the signs disagree.

[Exact check](settlement.py) · [Terminal records](settlement.json)

## Preparation and observer records

Start at L0 with blank edges, load deviations $s,-s,t,-t$ at
0,10,15,6 respectively, for $s,t=\pm1$. All other homes have single
loads. In half units give 0 ten, give 1,5,19,14,6,15 seven each,
and give the remaining homes six each. The settlement proof allows
any initial hands.

Compare free evolution from two cuts. The first is the opening itself.
The second follows four moves of the sign at 0 along
0→1→5→19→14 and a strict comparison with 10. For the latter, take
the selected five contacts with approval, leaving 6 and 15 untouched.
The squared edge cost is now five. Homes 6,10,14,15 each have one
spare half. The checker replays a positive native branch for each
sign choice. Neither a particular work reading nor a phase tag
is required for settlement.

After the selected writer, the remaining signs are the two probes.
On the unrestricted opening the signs can meet in other combinations.
Neither an early hit nor a miss changes the almost-sure conclusion.
No inference about which sign travelled where follows just from
eventual settlement.

## Every history has a path to the next cancellation

Retain the two lists of signed homes, the edges and their squared
cost $E$. With $p$ pairs the spare reserve in units is $9-2p-E$.
All placements communicate by directed half payments on this connected
graph. A possible unit change $f$ on an edge with value $e$ costs
$w=1+2ef$. Each end needs $w$ spare halves for a positive odd bill
and $w-2$ for a strict bill if positive. Interchange of carried prices
does not change the funding test. Both outcomes must be affordable.
An odd hold leaves prices unchanged and both strict settings give
the same bill. Thus $E+w\le9-2p$ permits an odd move and
$E+w\le11-2p$ permits cancellation under some allocation.

The checker uses the [second-meeting transitions](../second_meeting.py)
to enumerate every such change and every permitted face descent.
It starts a backwards search at each possible immediate strict
comparison and follows actual predecessors with the same pair count.
This never assumes that a face descent may be reversed. Every reachable
positive-pair record is found. The search also follows all strict
outcomes forward through every face descent to stability. Global sign
reversal negates the edges and preserves the funding and face tests.
No equality of detector probabilities under reversal is used.

| Start | Signs | Two pairs | One pair | Maximum steps to next strict, by pair count 2 / 1 |
|---|---|---:|---:|---:|
| Blank | same | 18,997 | 3,733 | 4 / 6 |
| Blank | opposite | 8,402 | 1,685 | 4 / 5 |
| Written | same | — | 3,673 | — / 6 |
| Written | opposite | — | 1,611 | — / 5 |

These are counts of reduced records and shortest paths, omitting
payments to allocate reserve. Each omitted allocation takes finitely
many offers. After both strict events only face payments can change
an edge and each decreases $E$ by at least one. The prices obey
$Q\le12$ even after both cancellations. Every required ready answer
has conditional probability at least $\exp(-12/16)$ regardless of
the hand. Sum over all work and phase answers. There are finitely many
classical ledgers and every specified offer has positive probability.
Consequently from any unfinished history a common finite block of
draws has a uniform positive chance of settlement. Iterating the
conditional failure bound gives probability zero of missing forever.
The block length supplies no deadline on a participant's clock.

## What remains readable

Both starting cuts give the same terminal possibilities for each
fixed orientation. The table lists each one. The receipt gives all
nonzero edges and all twelve contrasts for both choices of $s$.

| Signs | $E$ | Spare halves | $e_{6,15}$ | 6's product | 15's product |
|---|---:|---:|---:|---:|---:|
| same | 2 | 14 | 0 | 1 | 1 |
| same | 8 | 2 | $t$ | 1 | 1 |
| opposite | 5 | 8 | $t$ | 0 | 4 |
| opposite | 5 | 8 | $t$ | 4 | 0 |
| opposite | 8 | 2 | $t$ | −1 | −1 |

Each named home participates in both of its faces. In a continued
lottery each can update its product at its own face questions. After
the last edge change both readings are refreshed almost surely, even
counting waits. A home cannot infer a last change from silence. If
records stop at settlement, reconstruct the terminal readings on a
shared cut from delivered changes, including zeros inherited from the
opening. A home need not have seen a fresh question on each face at
the instant of stopping.

At fixed known $t$, the three incident edges suffice to determine $s$
on every terminal outcome only at homes 0 and 10. With total spare
reserve also supplied the list is 0,3,4,8,10,13,14,18. In particular
the two $E=8$ alternatives at fixed $t$ agree on every incident edge
of 6 and 15. Their larger face reports distinguish them. The late
products give no propagation speed or independent radiation test.

## A positive lower bound on the exclusive costs

Take the written cut and require the next proposal to be an approved
load comparison on 6–15 with either setting. Its probability is at
least $(13/600)\exp(-7/16)$. All homes become single with $E=6$.
For equal opening signs faces 5 and 9 are enabled. Either may go
first, leaving the other enabled, and both orders reach $E=2$.
For opposite signs only face 9 pays and leaves $E=5$. Reserve
movements and waits can delay these outcomes.

From the free blank opening insert the probe comparison at any of
six positions in the five writer contacts. These are disjoint offer
words. The probe comparison acts on neither endpoint of any writer
contact. Sum all tags and both strict settings. The six incoming
pairs of prices sum to $8.5+8+7.5+7+6+7=44$ units in any such order.
The probability of the exclusive cost for the given signs is therefore
at least

$$
6(13/1200)^4(13/600)^2\exp(-44/16)
=2.4801\ldots\times10^{-12}.
$$

This deliberately conservative bound certifies positive weight.
It is not a frequency estimate. For the written cut the simpler
bound above exceeds 0.01398.
