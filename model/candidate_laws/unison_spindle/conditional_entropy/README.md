# Which comparisons pay for a change of area?

**Spindle supplies the finite count. Its geometric meaning is open.**
On a settled sphere four sign combinations can give just three
distinct transaction records. Another sequence
gives eight possibilities and five records. These are the two counts
in the OPH entropy argument. On one sphere, the first radial scalar
model with the proposed surface correction gives incompatible costs
for the same entropy slope. Changing a common conversion factor cannot
resolve that discrepancy.

**The count extends through the stop.** For a given layout, initial
loads and stop length, a receiver can count the signs revealed by
every transaction. Each extra revealed sign halves the probability
of that [complete transaction history](INCIDENCE.md). On 111
spheres the final write alone supplies a comparison with different
counts at the same stop. The analogue and hand readings are a
separate part of the journal.

| Question | Evidence |
|---|---|
| [1 and 2b · Can all gates miss a regional entropy change?](OPENING.md) | [Two active preparations and a split pair](opening.json) |
| [1 and 2b · Can shared information change while each list stays fixed?](OPENING.md#two-pairs-and-one-shared-bit) | [Signed transfers](two_pairs.json) and [the bound for complete load histories](INCIDENCE.md#what-changes-if-the-opening-varies-too) |
| [1 · Does the repair itself give the count?](#the-count-in-the-transactions) | [Design](STOCK_PLAN.md), [reader](stock.py), [finite proof](Stock.lean), [all cases](surface.json) |
| [1 and 2b · What about every transaction through settlement?](INCIDENCE.md) | [Decoder](incidence.py), [8,917,920 checked contacts](incidence.json) |
| [2a · Do measured hand answers depend on settings that leave transfers alone?](HANDS.md) | [Earlier deliveries](archive.json), [eight matched pairs](matched.json) |
| [2b · Does keeping more information fix the entropy?](LABEL.md) | [Finite partitions](selector.json) and the [conditional calculation](interval.json) |
| [2b · Can either receiver test a single price for area?](PRICE.md) | [All 176 histories](price.json) and [second calculation](second.json) |
| [How to repeat every test](REPLAY.md) | [Spindle](spindle.json), [Loom](loom.json), [separate executions](replay.json) and [examples](sample) |

## The count in the transactions

**1 · Preparation.** Use the two copies delivered to homes 0 and 319.
Count the common reports once. Each active write advances the origin's
reference by $\pi/(6\log 3)$ modular units. Matching the active labels
assumes the common preparation. The two receipt clocks run to different
seals. No scheduler time enters the comparison.

At a meeting of two homes with odd total load the lower address gets
the extra unit if its measured opening exceeds its partner's. The two
outgoing loads are consecutive integers. Require either one or both
participants to have one appointment left, each with a different
neighbour who also has just this contact left. Call those last
contacts children. Choose cases where one central winner would make
the two entering loads equal at every child. Call that branch quiet.
On the other branch each child sees the same two consecutive loads in
some order. The winner of every child is then visible in its transaction.
On the quiet branch the two equal loads stay put for either sign.

Use writes 2 through the penultimate active write. Choose disjoint
groups from the appointments before reading loads. Prefer two children,
then the smallest central edge index. Within each write take the first
eligible group by that order. A tip's entering load is already determined
without any of the group's signs. The only later contacts involving the
central outputs are these terminal children. In both branches all the
contacts in the group preserve the load histogram. Thus even requiring
a next active write selects neither winner. A later stopping date could
depend on the signs. We never condition this count on that date.

**A real example.** On [L2-825093](sample/spindle/records/L2-825093)
at active write 4, homes 309 and 317 enter with loads 1 and 0 and
record the same loads after comparing. Home 154 then meets 309 at
loads 1 and 1. Home 314 meets 317 at 0 and 0. All three measured
opening differences are positive. Both children leave their loads
unchanged. Both receivers see the same transactions. Home 0 receives
the last active report by its write 75 and seals at 76. Home 319
finishes receiving at 73 and seals at 74.

**Why this realizes the stock.** Under the [law](../../unison_loom/law.py)
the independent opening differences cancel the incoming meter means.
Their signs are fair given the preceding records and the other current
comparisons. For $k$ children write $m=2^k$. The joint register keeps
the transactions and the $k+1$ comparison signs. Its $2m$ words have
equal probability. The inside register keeps the transactions alone.
There is one quiet entry with $m$ completions and $m$ exposed entries
with one completion each. These give the reference probabilities
$d_i/Z$ of the [finite stock proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222).
This claim concerns the specified subrecord. An observer who also
keeps the opening signs distinguishes all the completions.

| Contacts | Observations | Quiet sign words, in binary order | Exposed sign words, in binary order |
|---|---:|---|---|
| Central and one child | 13,316 | 3,370 and 3,292 | 3,325 and 3,329 |
| Central and two children | 305 | 37, 39, 46 and 43 | 39, 36, 32 and 33 |

The word starts with zero on the quiet branch. The remaining bits
record whether each lower address has the larger reading. Counts use
176 complete L2 Spindle spheres and one group at most per write.
Fairness follows from the instrument assumption and selection rule.
Frequencies are checks. The histories need not have fixed length.

## What the count proves

Let $p$ be the quiet probability, varying the branch weight while
keeping the exposed words equiprobable. In nats the inside entropy
and mean logarithmic completion count are

$$
 S=H_2(p)+(1-p)\log m,\qquad K=p\log m.
$$

Thus $S+K\le\log(2m)$ with equality at the actual fair reference.
At that reference $S'=-\log m$ and $K'=\log m$ per unit change
in $p$. [Lean](Stock.lean) checks the child rule, the distinction
of exposed words, the derivatives in the OPH entropy definitions
and the cancellation of a common price. Compare the existing
[three-entry proof](../../../archived_laws/unison/proofs/common/settled/relay/Fork.lean)
and [five-entry proof](../../../archived_laws/unison/proofs/common/settled/sky/Sky.lean).
The mapping from delivered packets to their hypotheses uses the
selection argument above and the [exhaustive local checks](test_records.py).

**Two links still need evidence.** In the unmodified law $p=1/2$
conditional on any eligible preceding preparation. Reweighting the
branches is a mathematical variation. A prior choice of source
cannot change these conditional odds under the same independent
instrument. To realize the sky proof one needs a measured incidence
or detector response that varies and identifies the relevant
probabilities. One must also show that the completion count tracks
an independently measured area at fixed proper volume. The same
histogram or a common seal does not measure either quantity.

The [area test](PRICE.md) challenges one assignment of both links.
Other possibilities include a regional register with conditional
information from later reports, a varying frequency of *reaching*
the eligible contacts and radial profiles unresolved by the meters.
A direct check of the incidence route would allow the frequency of
the eligible contacts to vary with a separately calibrated range,
count every opportunity including misses and predict the angular
response on held-out records. No result here establishes gravitational
coupling, physical expansion or the continuum limit.
