# OW-08 · When do two signed excitations disappear together?

**At the minimum reserve for an encounter, the pair cancels almost
surely.** The two signs disappear on a shared comparison. A shortest
path of edge records remains between their starting homes. The two
participants can send the released reserve to separate receivers.
Those receivers alone can be fooled by a release with no encounter.

On an independent preparation, [observer 6](RELEASE_CLOCK.md)
distinguishes two incoming phases by its work answers even when
both the payment and the probability of release are identical.

[Ledger check](encounter.py) · [Counts](encounter.json) ·
[Same-history detector test](MEETING.md) · [Source calibration](PAIR_ENERGY.md).
Run `python -m model.candidate_laws.duet.openwave.encounter`
from the repository root.

## 2a · What must the observers see?

Use the [Duet rule](../SPEC.md) on L0 with blank edges. One vacancy
and one double are the only departures from single loads. The two
deviations have opposite signed crossing records. They are
[mobile and repeatedly identifiable](row_04/MOBILE.md) when alone.
For this test follow each sign on the matching sequence of contacts
up to their first strict comparison. At that comparison the observers
must both report single loads and the newly available reserve. A
like-sign encounter must fail this test.

In the [three-contact example](MEETING.md), the signs arrive from
0 and 9 at homes 1 and 2. On their second ticks both disappear. On
their third ticks the observers pay half a unit each. Homes 5 and 3
receive the halves on their own first ticks. The reversed signs give
the opposite edge readings. The like signs arrive and survive. No
payment is then available at those homes. Keeping the two initial
signs at their origins leaves enough reserve to pay **both** receivers.
This control is why the joint record includes the arrivals and the
middle comparison. The exact calculation gives a positive probability
for those particular records. The general result below does not
require either sign to take a specified route or reach a given tick.

## 1 · The minimum budget also suffices almost surely

Let $A,B$ be the initial vacancy and double and $a,b$ their current
homes. Put $d=\operatorname{dist}(A,B)$ in contact steps and let $S$
be all reserve above the floor, counted in whole work units allowing
halves. With $S<d-1$ the [distance bound](CUT.md#1--exact-threshold-for-a-single-pair)
excludes a meeting. At $S=d-1$ any distribution of the reserve and
any individual opening hands suffice. All proposals remain active.

Before cancellation the load cost stays two. The signed incidence
and budget give, for the actual edge record $e$,

$$
 De=\delta_A-\delta_a+\delta_b-\delta_B,\qquad
 \|e\|_1\le\|e\|_2^2\le d-1\le4 .
$$

Use the incidence convention with the positive end first. Orient
each integer unit toward the negative end. A nonempty directed cycle
would cost at least five because there are no triangles or squares.
Thus the unit flows decompose into two paths, allowing zero length.
An $A$ to $B$ path would cost at least $d$. The paths must therefore
run from $A$ to $a$ and from $b$ to $B$. They cannot intersect, since
joining at an intersection would give the forbidden shorter walk.

Hence either sign can retrace its own path, removing an occupied
edge and refunding a half at each end. The other possible odd
outcome is a hold and is affordable too. This argument uses only the
current divergence and cost, so it covers previous face releases.
Return both signs to their starting homes. The edge record is then
zero. Directed reserve transfers can restore any placement of the
spare halves. The [funded shortest path](CUT.md) reaches cancellation.
From every reachable ledger there is thus a finite positive path to
a strict event. There are finitely many ledgers, all offer probabilities
are positive and $Q\le7$ until cancellation. Each required ready answer
has conditional probability at least $e^{-7/16}$ regardless of past
turns. Sum over detector outcomes after each operation. The chance of
missing a strict event in $k$ blocks of a common bounded length is
at most $(1-p)^k$ for some $p>0$. The probability of missing it forever
is zero. This gives no deadline on any observer clock.

When $a,b$ are adjacent the two paths joined by this last edge form
a walk from $A$ to $B$ of length at most $d$, hence exactly $d$.
All spare reserve was spent, and that last edge was blank. The strict
repair releases two units from the load cost, spends one to complete
the path and leaves one **half** at each endpoint above the floor.
The edge cost is now $d$. Every integral edge record with the same
divergence costs at least $d$ by the distance bound. A face release is
therefore impossible. The signs never reappear. The two halves can
reach any placement by payments. The same bounded path argument gives
recurrent visits to any specified placement almost surely.

## 2b · Which history is shared?

All 20 homes can [compare the finite records](HISTORIES.md) of any
completed meeting. Both initial displacements in the example can
be interchanged, as can the two later payments. Only the local
predecessors and matching contacts are needed. The paths in the proof
are reconstructed from edge signs on a consistent cut. They can differ
from the actual routes, which may include reversals and face releases.

| Initial separation | Ordered openings | Shortest signed paths | Possible final path and meeting edge |
| ---: | ---: | ---: | ---: |
| 1 | 60 | 60 | 60 |
| 2 | 120 | 120 | 240 |
| 3 | 120 | 120 | 360 |
| 4 | 60 | 120 | 480 |
| 5 | 20 | 120 | 600 |

The checker tests all **1,740** path and meeting combinations on the
integer rules. It funds both approaches and checks either final setting,
the two endpoint credits, the oriented final path, reversal of signs
and stability of every face. These are possibilities with positive
weight. Their probabilities need not be equal.

## What counts toward the criterion?

The [particle counting argument](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L562)
and the [local continuity identity](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L181)
account for the signs. The proof above adds encounter, disappearance
and the final edge record in Duet. The [energy comparison](PAIR_ENERGY.md)
checks that the endpoint credits are spendable. The [distant reading](OUTGOING.md)
uses a separate adjacent opening at the floor. It distinguishes release
from loss, with ordinary payments sufficient to explain that signal.

**Local Partial, forecast ⚠️ conditional on the signed pair.** An
independent review favoured partial credit for this operational
annihilation comparison. The [M4 precedent](https://github.com/openwave-labs/openwave/blob/944d755a9b2a38468f153804d21141eee404ecfe/MODELS.md#L263)
credits a limited pair encounter. The [published test](https://github.com/openwave-labs/openwave/blob/944d755a9b2a38468f153804d21141eee404ecfe/MODELS.md#L111)
also asks for radiation. The load alphabet, local cancellation rule
and load cost are declared. Which separated signs actually meet,
which path remains and which receivers can spend the release follow
from the process. If the signed deviations fail particle identification
at review, the result can remain 🚧. Charge conjugation of electric
species, propagating radiation and the two- and three-photon channels
of positronium remain open. Measuring the polarization and travel
time of the outgoing signal against the payment prediction would
distinguish a radiative interpretation. No physical length or
confinement scale follows from the static path.
