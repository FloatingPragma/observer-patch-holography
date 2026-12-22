# What do homes 0, 1 and 2 report together?

**2a · The outside comparison.** Home 6 offers one spare half-unit to
0. On the four specified offers below, home 3 receives it with
probability **0.72907184**. Joining 0 and 1 first or joining 1 and 2
first gives all **192** joint probabilities for the two outside reports
and the three final clock counts. Counting a shared comparison twice
would predict **0.78234990** after renormalization.

[Calculation](patch.py) · [Receipt](patch.json) · [R9](../../../candidate_laws/REQUIREMENTS.md).
From the repository root run

~~~sh
python -m model.candidate_laws.duet.quantum.patch
~~~

## 1 · A conditional experiment on the settled sphere

Use [Duet](../SPEC.md) with all 20 loads single, all hands in $e_4$,
zero seam readings and reserves at the floor except for one spare half
at 6. Condition on the directed reserve offers
$6\to0,\ 0\to1,\ 1\to2,\ 2\to3$ as the first four proposals. These
addresses and settings have positive probability independent of the
outcomes. Retain every wait and every empty donor. Adjacent offers
share a participant, so local lists already force the displayed order.
This is a small conditional calculation, separate from the free
[pulse archive](../openwave/HISTORIES.md).

Each participant adds one tick for its own ready answer, including
when its partner waits. At an offer a report identifies the directed
edge, the donor's previous surplus, both answers, the two resulting
clock counts and whether a payment occurred. Each address occurs once.
The recipient always starts empty. These fields recover both new
reserves and distinguish a wait from a ready but empty donor.

For example, in the [receipt](patch.json) the first two payments
succeed. At the third question home 1 reaches tick 2 while 2 waits at
tick 0. On the fourth question 2 and 3 reach tick 1 together. No
payment reaches 3. The composite carries the named clock counts
$(2,2,1)$ for its members. It has no assumed common tick.

## Two calculations of the same readings

First execute all $2^8$ strings of ready or wait answers through the
native comparison. Multiply the returned conditional probabilities.
Form the participant lists, check the two copies of each internal
report, retain it once in the history and hide it at the outer
interface. Read the two crossing reports and each member's clock.

Independently, construct a table for each home. Let
$p=\exp[-(3-\gamma)/16]$ and $q=p\exp[-1/32]$. The upper hand stays
upper under these offers. An empty participant answers ready with
probability $p$, a holder with $q$. Write $w(n,a)$ for the probability
of answer $a$ at surplus $n$. For a member with incoming report $x$
and outgoing report $y$, the table has weight

$$
w(0,x_{\rm receive})\,w(x_{\rm paid},y_{\rm send}).
$$

Keep only compatible reports. The second stock equals the first
payment, the second tick equals the sum of the two local answers,
and payment requires a holder and both ready. Each member supplies
only its own detector weights. To compose neighbours, match their
whole shared report, multiply the weights, sum over the shared report
and keep their individual clock counts. Include the two outside
answers once at the end.

Every legal full string has exactly one matching choice of internal
reports. The product contains each native conditional factor once.
The two groupings exchange finite sums over the same choices. This
proves equality for the full joint law on this preparation. The
checker also verifies identical support and every probability within
$10^{-12}$.

| Members | Outside edges | Joint outcomes | Probability of outgoing payment |
| --- | --- | ---: | ---: |
| 0, 1 | 6–0 and 1–2 | 64 | $(pq)^3=0.78900134$ |
| (0, 1), 2 | 6–0 and 2–3 | 192 | $(pq)^4=0.72907184$ |
| 0, (1, 2) | 6–0 and 2–3 | 192 | $(pq)^4=0.72907184$ |

Charging the two detector factors on 0–1 a second time leaves total
mass 0.86111643 and changes the final payment probability even after
normalization. Two copies of a reading describe one comparison.

## 2b · Whose journal reached the patch?

Use each home's complete local list at the prescribed cut as its first
reading, with its origin, including an empty list. At every delivery
version keep the previous entries and import the previous entries of
the three neighbours. For a patch $S$ at version $k$ the pool contains
exactly the lists from origins $o$ with $\min_{h\in S} d(h,o)\le k$.
This follows by taking the union of the single-home balls. Each copy
retains its origin's list unchanged. The same argument covers any
stopped lists under this copy rule.

[Corollary on patches](../../../../paper/reality_as_consensus_protocol.tex#L823)
and [Lean's patch proof](../../../../Lean/Geometry/PatchObserver.lean)
give the precise hypotheses in `pool_iff_ball`, `pool_succ`, `patches_agree`
and `pool_union`. They establish the journal claim. The detector
calculation above establishes the additional interface comparison.

On the example with a wait, the checker builds versions 0 through 5
and compares each pool with independent shortest paths. The two
overlapping pairs each hold 2, 6, 12, 18, 20, 20 origin lists. The
triple holds 3, 8, 14, 19, 20, 20. A missing or repeated original
entry in 1's list fails the known offer sequence. An altered shared
tick fails agreement with 0. Matching copies arriving from different
homes coalesce. These checks use the specified cut and offer list.
They establish neither autonomous detection of completion nor an
elapsed time per delivery version.
