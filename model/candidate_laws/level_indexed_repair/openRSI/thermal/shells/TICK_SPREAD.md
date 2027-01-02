# How uneven must the intervals between receipts be?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** On each of three preparations, at least one of observers 19 and 40 must have a longest interval **over 36% longer** than its shortest, if they describe the exchange with a stationary relative clock rate. A fixed duration per receipt for each observer fails even with arbitrary waits, different gains and unknown time origins.

[Two histories](rate_transfer.json.gz) · [Middle history](three_replies.json.gz) · [Procedures and trials C, E and D](THREE_REPLIES.md) · [Exact replay](tick_spread.py)

## Six events within a single purchase

Count receipts at each station from the purchase start. A carried mark means that the named receipt at the other endpoint must already have happened. Compare within one priority. The same inequalities hold separately for every one of the 104 purchases and both priorities.

| Trial | k | At 40[k] | At 19[168] | At 40[k+97] |
|---|---:|---|---|---|
| C | 51 | knows 19[80] | knows 40[136] | knows 19[191] |
| E | 48 | knows 19[80] | knows 40[133] | knows 19[191] |
| D | 45 | knows 19[80] | knows 40[130] | knows 19[191] |

The following arrows are strict causal comparisons. The two horizontal runs count gaps between receipts at one observer.

```text
19[80] → 40[k] ── 85 gaps ── 40[k+85] → 19[168] ── 23 gaps ── 19[191] → 40[k+97]
```

Observer 19 has 88 gaps enclosing 85 of 40's. Then 40 has 12 enclosing 23 of 19's. Equivalently, using just the two native receipt clocks, the inferred number of 19 ticks per tick at 40 must move from below $88/85$ to above $23/12$ if one tries to describe each enclosure with a constant conversion.

To compare proper durations in any stationary reconstruction, express both in one observer's units using the proposed constant positive relative rate. Write $a,A$ for the least and greatest gap at 19 and $b,B$ for those at 40. Then

$$
88A>85b,\qquad 12B>23a,\qquad
(A/a)(B/b)>1955/1056.
$$

The product cancels the conversion. At least one ratio exceeds $\sqrt{1955/1056}>1.3606$. If one clock assigns equal elapsed time to every receipt gap, the other ratio must exceed 1.85. If each gap lies within a fraction e of its own station's nominal period, then $((1+e)/(1-e))^2>1955/1056$, or **e above 15.277%**. This does not require a common starting event or a specified propagation time.

**If the comparison continues into the next purchase,** 40[k+100] is the first receipt there and already carries 19[197] from this purchase. Replace 23 and 12 by 29 and 15. The product now exceeds $493/264$, requiring one ratio above 1.3665 and e above 15.488%. This uses an interval crossing the cut. All 618 internal boundaries meet that condition.

## Why the bounds are sharp for these records

Include the full endpoint records, with only local order and the precedence of every carried mark. Do not require a common deadline, a minimum travel time, or transfer of elapsed times across preparations. First permit ties. Put $p=85/88$ and $q=23/12$ within one purchase or $q=29/15$ for the entire block.

* Set 19's gaps to one. The reader constructs dates at 40 with gaps in $[1/p,q]$.
* Set 40's gaps to one. It constructs dates at 19 with gaps in $[1/q,p]$.

For either construction, date receipts on the uniform clock by their ordinal. Initialize every other date to its carried ordinal on that clock, or zero for marks before the interval. Sweep forward imposing the minimum gap, then backward imposing the maximum. The replay checks both gap bounds and every carried comparison in both directions. This works on each single purchase and on each whole block.

Add the first assignment to t times the second for $t\ge0$. The two upper bounds on the gap ratios are $(1+tp)/(1+t/q)$ and $(q+t)/(1/p+t)$. Their product is pq. The first increases continuously from one toward pq, so the two bounds coincide at $\sqrt{pq}$ for some t. To make every causal step strict, add an arbitrarily small positive multiple of a strict order of the same events. The reader verifies such an order exists by advancing either local book whenever the opposite mark has already arrived. Hence the stated limits are infima.

**Scope.** A receipt advances the installed clock. Physical time per receipt is the question. Delays in receiving or recording payments, a rate varying within a block, and a separate local oscillator are different explanations. The result excludes uniform receipt gaps on both sides under a constant relative rate. It allows the [matched whole-block comparison](MARKED_TIME.md) with variable gaps. It establishes no gravitational shift by itself. [Two local clocks](NEXT_GAP.md) give sharp limits when a single rule must work across seven preparations.
