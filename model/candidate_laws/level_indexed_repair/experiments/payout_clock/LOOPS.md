# Can the same elapsed readings work for every observer?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.**
The [tree comparison](GAPS.md) suggests counting completed
intervals inside each return. On 520 releases, observers 5170
and 4720 can place those readings in the correct order. Yet on
**every release** some other pair of stations contradicts
that rule in common units. On release 5172 even independent
changes of units cannot save it. A more restrictive prediction
for an independent clock follows below. The final law remains open.

[Archived paths](../../openRSI/thermal/shells/common_rates.json.gz)
· [Acquisition and original test](../../openRSI/thermal/shells/COMMON_RATES.md)
· [Exact certificates](loops.py)

## What changes off the tree

Use the single releases after joint clearance at 732 and
2124, stock one, seed 1477, placement zero. This is a new
calculation on existing records. We chose the witnesses
after reading the paths. The complete Level 4 openings
supply no readings here.

One payment funds the next. Position zero identifies the
grant and gives no receipt. Positive indices identify actual
receipts in the signed chain. The observers can compare those
originals. The index difference counts payments and assigns
no duration. We test which proposed dates respect their order.

Take one station's **consecutive** receipts i and j.
There are $L=j-i$ payments between them, including the last.
Let V count the distinct stations strictly inside, with
$n_v$ receipts each. One interval at the reporting station
plus all completed intervals inside gives

$$
G=1+\sum_v(n_v-1)=L-V.
$$

Test a duration of $2G$ and add consecutive durations to
date longer spans. On a tree excursion crossing each edge
once each way, $L=2V$ and $2G=L$. If the same interior
station occurs on both sides of a stop, counting intervals
afresh on each gap loses the interval across that stop.
The proposals can now disagree.

## Two neighbours suffice

At release 5172 let A be 4947 and B be 4726. Each starts
with its first new receipt. The first four at A occupy
positions 1, 29, 47, 59. At B they occupy 2, 46, 54, 60.
Use the following two intervals on each clock.

| Observer | Receipts | Positions | Payments L | Sum of 2G |
|---|---|---|---:|---:|
| A | first to third | 1 to 47 | 46 | 30 |
| A | third to fourth | 47 to 59 | 12 | 12 |
| B | first to second | 2 to 46 | 44 | 48 |
| B | second to fourth | 46 to 60 | 14 | 6 |

Divide each observer's first duration by its second. The
first interval at A strictly contains the first at B.
The second at A lies strictly inside the second at B.
Under **any positive affine conversion** the ratio at A
must exceed that at B. The gap proposal gives $5/2$ at A
and 8 at B. Even independent relative errors up to 28%
on all four proposed durations cannot restore the required
order, since $(5/16)(128/72)^2<1$.

## How much correction could survive?

On each consecutive gap set $D=L+t(2G-L)$. Keep one t
and common units for all stations. Allow an independent
origin for each station on each release. Require every
receipt to follow the previous one in the chain. On these
paths the exact interval is

$$
-1/49<t<1/47 .
$$

Write $m_i$ for the cumulative sum of $2G-L$ at the
station receiving at i, starting at zero on its first
receipt. All proposed dates have the form
$i+t m_i+h_{u(i)}$, with $u(i)$ the receiver. This
representation absorbs the first receipt index into the
arbitrary origin.

On release 450, compare the two transfers from position
340 to 341 and from 5 to 6. These go from 450 to 521 and
back in the opposite direction. Their two positive date
differences sum to $2-94t$ after the origins cancel.
The transfers from 341 to 342 and 4 to 5 between 521 and
596 give $2+98t$. This proves both strict bounds.

At each limit the replay constructs origins giving
**weak** order on every release. It starts them at zero.
For each consecutive pair in turn, raise the second
station's origin just enough to remove any reversal. Since
a later change could spoil an earlier comparison, the
certificate then checks every inequality again on the final
origins. All hold. Interpolating each endpoint with the
strict dates at $t=0$ proves sufficiency throughout the
open interval. Separate checks at $t=1$ test translations
of 5170 against 4720 and find a contrary pair of direct
transfers somewhere on each release.

## Who restarts the counts?

Let **each payee** keep its own count throughout a release.
A receipt completes an interval if that payee has already
received, even if a different observer started a new gap.
Through position i write $V_i$ for the number of different
payees at positions 1 through i. Twice the number of
completed intervals is $2(i-V_i)$. This gives dates

$$
d_i=i+t(i-2V_i).
$$

A first receipt advances the date by $1-t$ and a later
one by $1+t$. Thus **every** chain preserves strict order
for $-1<t<1$. At $t=1$ first receipts can tie. The
archive has 96,427 first receipts including the initial
one on each release, and 132,185 later receipts. Twice the
completed counts on the four spans above are 52, 14, 50
and 18. The two ratios now have the required order.

The narrow limits above concern restarting the interior
counts at each gap. Order on a single chain cannot
distinguish positive increments on that chain.

## What to time independently

Suppose each directed contact has a fixed positive cost and
each opposite pair of costs sums to two in common units.
The four intervals in the table each contain every contact
as often in one direction as in the other. The directional
differences therefore cancel. This model predicts
**23/6 at 4947 and 22/7 at 4726**. Both predictions survive
arbitrary directional bias within the stated class.

The individual gaps need not agree. Give 4947 to 4726 a
cost $1+\epsilon$ and its reverse $1-\epsilon$, with
$|\epsilon|<1$. Leave all others at one. This changes
the first gap at 4947 from 28 to $28+\epsilon$ and leaves
the third at 12. Timing those two gaps separately can
distinguish the proposals that the four longer intervals
cannot. Neither a common price per round trip nor a
calibrated proper duration follows from these records.

Run `python -IBS loops.py`. The decompressed archive has
SHA-256 `99582fef992a6241b6d5c72c98fa06553a8a6425bdb2e6c18f8ad950359ff012`.
