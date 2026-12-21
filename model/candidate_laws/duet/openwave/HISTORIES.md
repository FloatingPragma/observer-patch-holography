# Which history do the twenty observers share?

**2b · Agreement.** Observer 0 sends a payment at tick 18 and gets
it back at 3633. Observer 19 receives it at 3510 and sends it on at
3538. All 20 homes can put these four events in that order. They also
agree on **345,526 pairs** of questions for which their records force
neither order.

**2a · Clocks.** The two intervals are 3615 ready answers at 0 and
28 at 19. A wait adds a question without adding a tick. The observers
can neither subtract one interval from the other as a propagation
time nor infer an elapsed time from the order alone.

**1 · Scope.** This uses the [archived Duet pulse](row_04/README.md)
on the complete L0 sphere, all single loads, all hands in the upper
doublet, zero seam readings and one spare half at 0. The archive
stores participant records with immediate predecessor references
and the delivery horizon. The [check](histories.py) reconstructs
all earlier deliveries from those records under the [specified
copy rule](../SPEC.md). These are reconstructed versions, with no
claim that the archive contains separate recordings of each import.

[Receipt and both input hashes](histories.json). From the repository
root run `python -m model.candidate_laws.duet.openwave.histories`.
The [seed replay](row_04/replay.py) is a separate check.

## The first version at which a report is visible

Each participant counts all questions of each kind at each contact
address. The second reserve question on edge 22, for example, is the
same payment in both homes' lists. Use kind, address and occurrence
as the key. Check that all participants agree, then replace archive
offsets in predecessor references by these keys. The packet digest
uses a dictionary sorted by key and excludes simulator probabilities.
Sorting this dictionary supplies no causal edges.

At version zero, after the pulse experiment, each home has all the
packets it wrote with other participants. Each step unions its last
version with the same version from each of its three neighbours.
The distance $d$ counts hops on the 30 delivery links. A face
question has five original witnesses. It adds no delivery links.

Let $L_j$ be home $j$'s initial packet set. At version $r$, home
$i$ holds exactly

$$
\bigcup_{j:\ d(i,j)\le r} L_j .
$$

This follows by induction. Keeping a packet permits a walk of zero
additional hops, and importing a packet adds at most one hop. Every
positive shortest path starts with an eligible neighbour. Apply
[`thm:journal-ball`](../../../../paper/reality_as_consensus_protocol.tex#L787)
to the origin lists, then forget which home supplied duplicate
copies. [Lean's shell result](../../../../Lean/Geometry/ObserverReceiptShells.lean#L59)
and [round-zero event lemma](../../../../Lean/Geometry/RepairEventJournal.lean#L373)
use precisely this retention and previous-version import. The first
arrival of a shared event is the **minimum** distance to any of its
participants. The live-update formula $r_{\rm write}+d$ applies
when each version appends a fresh local event. Duet puts the entire
stopped list in version zero.

| Observer | Version 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 3,728 | 9,444 | 17,266 | 25,072 | 27,149 |
| 19 | 3,761 | 9,572 | 17,422 | 25,170 | 27,149 |

The origin diameter is **five**. Each home has one antipodal home.
Every packet has at least two participants, so at least one lies
within four hops. The test checks all 20 times 27,149 first arrivals
against shortest paths. For example, 19 receives 0’s first packet at version 3, while
0 receives 19’s first at version 1. This asymmetry reflects the other
participants. Each home is missing packets at version 3
and has every packet at 4. Another union changes nothing.

An asynchronous replay advances one home whenever all its neighbours
have published the version it needs. It keeps the earlier versions
available. All 80 publications agree slot by slot with the simultaneous
construction. For any schedule to this fixed horizon, the sum of
missing versions decreases, and a least advanced home can publish.
[Lean's asynchronous journal theorem](../../../../Lean/Geometry/RepairEventJournal.lean#L458)
requires that readiness rule and a common finite horizon. A missing
neighbour input and a conflicting copy of 0's first packet are both
rejected by the checker. The original run stops delivery by comparing
every journal size with the total event count. This does not supply
a local seal of the original lists, a unique supplier or a locally
chosen stop. The extra unchanged version is a control.

## The least order on the events

To include delivery itself, give the publication of version $r$ by
home $h$ the key $(h,r)$. The local events at $h$ precede $(h,0)$.
Each publication $(h,r+1)$ reads $(h,r)$ and the version $r$ of each
of its three neighbours. These dependencies point to a higher layer.
They can neither create a cycle nor order two previously unordered
repair events. From the contact lists, common import rule and recorded
horizon every recipient reconstructs the same least extension. The
publication order is reconstructed. The following counts describe
only the underlying repair events.

Each receiver takes the packets in its own arrival order and rebuilds
all 20 local streams by following the immediate predecessors. A packet
can arrive before its predecessors, so the receiver defers it until
the dependencies are present. The resulting total traversals differ.
Every reconstructed local stream matches the original. Independently,
taking consecutive pairs directly from the 20 original streams and
merging duplicates gives the same **57,573 direct links**.

The union has no cycle. Its strict transitive closure contains
368,175,000 ordered pairs. Forward ancestor unions and reverse
descendant unions give the same count. Every comparison required by
a shared record is present and every unforced pair remains unordered,
by [`thm:least-shared-witnessed-order`](../../../../paper/reality_as_consensus_protocol.tex#L1132)
and [`shared_order_least`](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L127).
All 103 payments form a chain. The checker rejects a link from return
back to emission. For a second control restrict the first questions
on faces 0, 1 and 5 to homes 0, 2 and 5. Each sees two, each pair of
homes shares just one. Reversing the comparison between the first
and last in that restriction creates a cycle while preserving all
pairwise overlaps.

## What can a scheduler change?

**A fixed set of questions and their dependencies.** Keep every
proposal, choice and readiness draw attached to its event. The archive
saves answers, so freezing a draw means choosing any point in its
recorded outcome interval. Replaying the original pseudorandom
sequence in a different order would reassign the draws.

Any two available events have disjoint participants, since the
questions of each participant are chained. Every seam they use
belongs to their participants. A face uses all five homes. Disjoint
steps commute on these registers and leave the same two packets.
Each step reduces the number of unwritten packets, and a finite
acyclic graph with packets left always has an available one. These
are termination and joinability in [`thm:confluence`](../../../../paper/reality_as_consensus_protocol.tex#L220).
[Lean's contact proof](../../unison/Consensus.lean#L367) assumes
two endpoints and strict priority on overlaps. The argument here
extends the disjointness step to five-party events explicitly.

On this opening every readiness filter acts as a scalar on the
upper doublet. Accepted load contacts rotate it without changing
this fact. The check therefore recomputes the operational records
from the local reserves and the frozen answers, testing the archived
probabilities to $10^{-12}$. It compares two complete service orders
placing the return as early and as late as allowed. Every packet
agrees, including the local tick labels.

**Stop on return.** The return has **27,135** strict predecessors
and no successors. Thirteen questions are incomparable to it. Serve
its predecessors first. The return can then come before or after
all thirteen. Both schedules have the same 103 payments. If the
experiment cuts the record immediately on return, one list has
27,136 questions and the other 27,149. Home 2 ends at tick 3750 or
3752. For example, the 559th question on face 7 is absent from
the shorter list. Thus the **stopped archive depends on the cut**.
A complete fixed graph and an experiment that stops partway through
it answer different questions. A local comparison can retain the
return and exactly its predecessors in both cases.

**Change an overlapping priority.** Starting afresh, let 0 offer
its sole excess to 1 and to 6. Both pairs answer ready on draws
below 0.9. The first recipient keeps the payment and the second
offer finds an empty reserve. Reverse the priority and the other
home gets it. This is a native control on a different proposal
order, outside the fixed graph.

## Which inputs can affect the answer?

The proposal lottery reads no hand or price. With fixed event draws,
the inputs to a question on this opening are confined to its
participants and their incoming records. Inductively the union
of the participant lists of its predecessors, including the question
itself, bounds its initial support. A face is a single joint operation
here. Three-neighbour delivery distances do not bound that operation.

For the first question of 0 the support is just 0 and 6. As a
separate native control, replace the upper ray at 19 by $e_0$.
The entire first comparison stays identical. Make that replacement
at 0 instead. Its ready probability drops from .946369 to .803523.
A draw of .90 changes the answer to wait. By 0's second question
the dependency bound includes 19. Inclusion alone predicts no change.

The [support theorem](../../../../paper/reality_as_consensus_protocol.tex#L986)
and [Lean scheduler bound](../../../../Lean/ObserverPatchHolography/Locality/AdaptiveScheduler.lean#L150)
include everything the scheduler consults. They assume local updates
on the specified neighbourhoods. Here the explicit participant
argument handles joint updates on a fixed word. The return monitor
consults the passage through 19 and back to 0. The delivery stop
consults the whole archive. Neither stop is a local reading available
at an unrelated home through the native comparison alone.

Finally take the first quiet 0–6 proposal with the same prices. For
each pair of answers use the tensor product of the two readiness
operators. Follow it by the opposed unitary turns only for two ready
answers. The squared operators sum to identity since each site's
effects sum to identity and the turns are unitary. This meets
[`prop:nosignal`](../../../../paper/reality_as_consensus_protocol.tex#L1034)
and [`ptraceFst_local_kraus`](../../../../Lean/ObserverPatchHolography/Locality/NoSignalling.lean#L169)
for any remote reference. The checker tests all 625 entries of the
completeness relation. For a mathematical control entangle the local
rays $|00\rangle,|44\rangle$ equally with two remote labels. Summing
every outcome leaves the first remote probability at .5. Selecting
two ready answers gives .418909. Access to that selection requires
the local reports. This reference tests the channel identity. The
archive itself uses product hands.
