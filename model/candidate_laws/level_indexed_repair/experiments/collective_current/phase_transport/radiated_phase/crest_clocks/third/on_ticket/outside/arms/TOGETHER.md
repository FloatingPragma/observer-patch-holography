# Two local clocks stay within one tick

**On the ordinary six-unit Level 202 patch, observer 0 cannot count its 485th tick before 10 has counted at least 484. The same holds with the readers exchanged.** This applies throughout the first 485 ticks in every ordering compatible with the three books. Neither clock needs a prescribed rate. Reversing receipt priority gives room for a lead of two.

Level-indexed repair v0.1. The final law remains open. [Plan](LOCK.md) · [Reader](lock.py) · [Complete-sphere calculation](lock_sphere.py) · [Separate test of an input](INPUTS.md)

## 2a · Ordinary clocks

Use the [ordinary settled books](../../../../../../../flight_clocks/contact_clocks/README.md). Each end counts receipts from its own pilot. They compare those counts through a common neighbour. No one adds a mark, buys a trip or selects a starting hand. The calculation uses the direction, partner and order of each entry. Match the jth issue along a directed contact to the jth receipt there.

| Opening | Pair | Common neighbour | Pilots | Guaranteed ticks per end | Largest lead within that span |
| --- | --- | ---: | --- | ---: | ---: |
| Complete Level 0 | 0 and 12 | 3 | 11 and 23 | 6 | 1 |
| Complete Level 1 | 0 and 4 | 7 | 17 and 45 | 4 | 1 |
| Complete Level 2 | 0 and 4 | 7 | 65 and 67 | 5 | 1 |
| Bounded Level 202 | 0 and 10 | 3 | 7 and 25 | 149 | 1 |
| Bounded Level 202, six units | 0 and 10 | 3 | 7 and 25 | 485 | 1 |
| Same, priorities reversed | 0 and 10 | 3 | 7 and 25 | 485 | 2 |

The first four openings give every working station four units, seed 7481. The last two use seed 7453. All use placement 1. This is a new prediction about existing records. We used the contacts to fix the pairs and the minimum lengths before checking the tick orders. Each comparison uses just the two readers and their common neighbour. The pilots' books are withheld. The bound ends at the stated length even if some clocks keep agreeing longer.

## 2b · The comparison

For the ordinary order, write A(j) and B(j) for the two local receipts numbered j. In the first N ticks, the books require

    A(j) before B(j + 1)     and     B(j) before A(j + 1)     for 1 ≤ j < N.

For example, after tick j, observer 0 pays 3. Station 3 receives that payment before its next issue to 10. Observer 10 receives that issue before its next tick from 25. The opposite path uses the same relay with different tickets. The three-book reader checks the intervening ordinals directly. Independently, a second reader orders every local entry and links every internal issue to its receipt. It propagates the largest tick number already required on each side. Both methods agree through settlement.

In particular, stop at **any** collection of entries containing the predecessors of every included entry. Count the ticks at each end, capped at N. If one count is j the other must already be at least j − 1. No ordering consistent with these comparisons gives a larger lead. With priorities reversed the pilot comes before the relay at both ends. The payment still reaches the other end, but can now miss its next tick. The two books and relay permit two ticks at one end before the first at the other. The full graph of those three books gives the exact predecessor count max(0, j − 2) for each j through 485. This is a change in what the records constrain. It need not represent a physical slowing of a clock.

### Why these lengths hold for any starting hands

The service rule gives each working station up to three issues per turn, in cyclic order, keeping one unit when it can. Let L be a lower bound on its cumulative issues. Start at zero and visit each lane in the order of the rule. For each register h with initial holding s, update

    L(h) ← min(L(h) + 3, s − 1 + sum over neighbours v of floor(L(v) / 3)).

Every three successive issues necessarily pay each door once. Thus each term underestimates or equals what that neighbour has delivered so far. The two arguments of the minimum bound the next cumulative count from below by the service limit and available funds respectively. Induction uses the monotonicity of the minimum. Omitted neighbours contribute zero. A shortfall in this calculation ends the guarantee and need not end the real pulse train.

When the bound reaches 3n at all five stations on turn n, every one has paid every neighbour on each of its first n turns. The two even receivers issue before the odd relay and pilots. The payment after tick j therefore reaches the relay before its (j + 1)st issue to the opposite end. With the relay before the pilot in the receipt list this proves the required comparison. This reasoning uses the service order to predict actual entries. The reader needs no service dates.

For the three small spheres the lower bound uses only the archived neighbourhood. On bounded Level 202 it uses the [working chart](robust.json.xz), checked against the [opening](full_chart.py). The bounded [input chart](../../../../../../../../../data/L202-321-equal-stock-original.npz) has SHA-256 `e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a`.

### A separate prediction for the complete Level 202 sphere

Use [physical addresses](../../../../../../../../particle_identification/sphere202.py) with ascending payer priority. Set D = 2⁴⁰⁵. The readers are 0 and D + 6, the relay is D + 1 and the pilots are 2D + 1 and D + 5 respectively. At each end the relay precedes its pilot. Omit every home congruent to 139 modulo 257, even if a protection rule could keep it working. Keep the five addresses and all working contacts reachable within the given radius. The missing faces make no contribution to the lower bound.

| Contact radius | Working registers used | Guaranteed ticks at four units | At six units |
| ---: | ---: | ---: | ---: |
| 32 | 2,682 | 246 | 656 |
| 64 | 10,456 | 410 | 1,088 |

These are finite implications for the indicated ordinary openings with the given local funding, priority and contacts, including any starting hands. The contact radius bounds the calculation. It has no assumed length in metres. We have no complete Level 202 run here.

### What follows about proper time?

The unconditional conclusion is an agreement of tick counts within one or two ticks. To express it as a period ratio, suppose both sequences have constant periods on a common comparison axis and the matched chains take positive time. Use the first period as the unit. The sequences then have dates i and b + ri for i from 0 to N − 1. For a lead bound d, the two strict inequalities at each index i through N − 1 − d give

    i − r(i + d) < b < i + d − ri.

Compare the first and last bounds to eliminate the offset b. For N > 2d + 1 this requires

    1 − 2d/(N − 1) < r < 1 / (1 − 2d/(N − 1)).

At 485 ticks the ordinary interval is (241/242, 242/241). The reversed interval is (120/121, 121/120). At 1,088 ticks the complete-sphere implication gives (1085/1087, 1087/1085). These intervals are conditional on regularity. Applying the same strictly increasing nonlinear change to every date preserves every recorded order and can change the relative durations of successive intervals. The books alone therefore leave uniform proper periods, a comparison under motion and the physical scale unresolved.

## A tick that survives the priority change

The receipt clock above gives a different answer if a clerk enters the pilot before another payer. The [follow-up](ANSWER.md) keeps the pilots but uses the **first issue after a pilot receipt** as a tick, whoever receives that payment. The reader needs no relay entry to set its own clock.

### 2a · Why every pilot receipt gets a tick

For any ordinary opening with positive initial holdings, a working register always retains at least one unit. A receipt therefore forces an issue at the next opportunity. The same pilot can pay at most once per intake, since three consecutive issues use different doors. Each receipt from the pilot thus has a distinct following issue. Neither this pairing nor its position among the issues depends on the order in which the receiver enters a batch.

### 2b · What the two readers can agree on

Within the guaranteed span, the new tick j at the first end occurs no later in its book than the payment back to the relay after the jth intake. The relay receives that payment before its (j + 1)st payment to the other end. The other end records that receipt before its first issue after intake j + 1, **in either priority**. This proves the one-tick bound without any priority restriction, including in the [complete-sphere calculation](lock_sphere.py). Keep the original receipt result for comparison.

Even after the guaranteed span, the order constraints among issues survive every permutation of receipt priority. Indeed, the senders and outgoing partners depend on holdings and starting doors. Each intake contributes the same number of units and the same union of marks under any permutation, so induction gives the same issues. Within the graph of the three books, the dependencies of an issue are the previous local issue and the senders of all matched receipts since that issue, including their predecessors. Reordering those receipts changes none of these dependencies. Deleting receipts from this graph after carrying those dependencies forward therefore leaves the same order on issues. Agreement to one tick can still end as the streams thin out.

The [reader](answer.py) checks all twelve pairs of opposite priorities, two, three and six units at each of the four levels. The tick positions among issues and both lists of required opposite ticks agree through settlement on every pair. On the bounded six-unit comparison they stay within one through **562 ticks** in both orders. At tick 563 of observer 10 the three books require just 561 ticks of observer 0. The final counts are 1,060 and 1,072. The four-unit bounded comparison first permits a lead of two at tick 237. These extensions past the predicted lengths are observations on those seeds. No elapsed time or physical rate enters either check.

## Replay

Run `python -IB lock.py`, `python -IB lock_sphere.py` and `python -IBS answer.py`. The [original acquisition](../../../../../../../flight_clocks/contact_clocks/acquire.py) reproduces the [four-unit records](../../../../../../../flight_clocks/contact_clocks/pointer-books.json.gz) (SHA-256 `932fcf8e66036494e3b31bdf118004469993d2afa7f30a316c76cb232af4be7a`) and [other openings](../../../../../../../flight_clocks/contact_clocks/books.json.gz) (SHA-256 `f0054e025b7200ba30fa2cd0b95c76ea3343fb00db4a8cda7171af29bc6b5fa0`).
