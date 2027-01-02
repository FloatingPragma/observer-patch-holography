# Does a second visit cost as much as the first?

**2a and 2b · level-indexed repair v0.1 · complete Level 4.**
At 4468 four postings distinguish the returns of two
payments. Changing one door at 4466 changes that answer.
For a clock that prices first visits and repeats separately,
the prices must agree to **within 0.53%** if they and the
extra delay at the switch stay fixed across the comparisons
below. No duration in seconds follows. The final law remains open.

[Long forecast](RING_PLAN.md) · [Short control forecast](NEAR_PLAN.md)
· [Native acquisition](acquire_ring.py) · [Independent replay](ring.py)

## What the receiver reads

On [single chains](LOOPS.md) any positive first and repeat
prices preserve the order of the payments. Here two payments
compete. One leaves 4468 through 4427, the reference. The
other goes through 4471. At the next station, 4466,
door 2 selects a loop with many different payees. Door 0
selects a branching route that visits many stations more
than once. Within each pair this door is the only change.

Use ordinary openings with the prepared doors, seed 1477,
placement zero, stock one except at 4468. With **two** units
there, the first payment has to return before the second
leaves. Compare the signed books. They recover both routes
separately. Their interiors are disjoint.

With **three** units both payments leave before either
returns. Observer 4468 reads two issues, then a receipt,
then either another receipt or an issue. In increasing order
of delay on the variable route, the three answers are

1. 4471 pays and 4468 issues again.
2. Both pay before the next issue.
3. 4427 pays and 4468 issues again.

The middle answer includes an unresolved range of possible
delays. It requires no equality of physical durations.

| Reference payments | Variable route | Payments | Interior stations receiving once, twice, three times | Answer |
|---:|---|---:|---|---:|
| 1536 | Shorter loop | 1534 | 1531, 1, 0 | 1 |
| 1536 | First tree | 1536 | 226, 317, 225 | 2 |
| 1536 | Second tree | 1536 | 330, 109, 329 | 2 |
| 1536 | Longer loop | 1538 | 1535, 1, 0 | 3 |
| 14 | Shorter loop | 12 | 9, 1, 0 | 1 |
| 14 | First tree | 14 | 2, 4, 1 | 2 |
| 14 | Second tree | 14 | 3, 2, 2 | 2 |
| 14 | Longer loop | 16 | 13, 1, 0 | 3 |

Pair each loop with each tree at the same size. All 16
settings gave the forecast answer in both priorities and
both traversals. These are controls on prepared openings.
The four postings suffice for the answer. The profiles use
the separate serial books. Advancing one payment on each
of those routes until the first return also predicts
**every paid word** through that intake. The replay checks
the prediction against the parallel books. It uses no date
from the service.

## A delay that can hide the entire effect

Assume a common price one for a first receipt at an interior
station and b for each subsequent receipt there. Allow a
fixed extra cost h for choosing the tree at the switch
relative to the loop. It can have either sign. Within each
pair assume the answer is a nondecreasing function of the
variable route's total cost. The function can differ between
pairs. This assumes the receiver responds to the score and
has no separate response to the switch.

The two changed answers place each tree strictly between
the two loop costs. Each long tree has 767 repeat receipts
and each loop has one. At unit prices the tree falls halfway
between the loops, two payments from either. Therefore

$$
|766(b-1)+h|<2.
$$

This alone permits **any** b with the appropriate h.
That is why we registered the short comparison after
reading the long one. Each short tree has only six repeats.
Now we also need $|5(b-1)+h|<2$. Subtracting gives

$$
|b-1|<4/761.
$$

This limit is sharp for the stated responses. Choose
$h=-771(b-1)/2$. The residuals are opposite and each
has magnitude below two. In each pair a cut strictly
between its two scores separates the answers. The other
cut can lie beyond them. At the bound, at least one pair
would require different answers at equal or reversed
scores. If h is zero the long comparison alone gives
$|b-1|<1/383$.

If the delay can differ between sizes, each size can
cancel the price difference separately. A common time
unit, a stable response and physical time along other
paths remain to be tested.

## Why the same prices matter

Let repeat receipts cost **twice** the first receipt at
each station. Give first receipts price one on the variable
loops and two thirds elsewhere. These are fixed station
prices chosen after inspection. Only 4471 and 4466 on
the trees also occur on a variable loop, and each occurs
twice on each tree. For a tree of L payments the score is

$$
6+\tfrac23[(L/2-2)+2(L/2-3)]=L+\tfrac23.
$$

The loops cost $L-2$ and $L+2$. Every bracket survives,
even with zero switch delay. A fixed reference within
each pair still permits a monotone response. This test
cannot exclude rates that vary from station to station.

## Separate prices for two and three receipts

Even without a common repeat price, give each interior
station a total price according to its multiplicity.
The longer loop has four more single receipts than the
shorter one and must cost more. The single price is
positive. Set it to one and write the other two prices
as $2+x$ and $3+y$. On the long comparison with h zero,

$$
|316x+225y|<2,\qquad |108x+329y|<2.
$$

The coefficients count excess stations of each kind
over the loop. Inverting these two rows yields
$|x|<277/19916$ and $|y|<53/4979$. These are separate
bounds. A pair of prices must still pass both inequalities.

## Replay

Run `python -IBS ring.py` here. With the native simulator
run `python -IB acquire_ring.py` and
`python -IB acquire_ring.py --near`. The acquisition checks
the [opening](LOCAL.md), keeps the paid books through the
specified intake, runs to settlement and reads the first
four postings there. The forecasts give the door lists and
their hashes. The decompressed record hashes are

- [Long routes](ring.json.gz) `ecc41db7cc98fa9bca5de1cce781543b59cbbf28a8b5b29ee1e44de10344ebb0`
- [Short routes](near.json.gz) `f4106aefea759ae8efb1c164e78d51382c02175db876476d5c2dfee232c1cb04`
