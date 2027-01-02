# Which clock readings predict a return?

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
At 4468 two payments leave together. Which returns first?
Four releases rule out every fixed linear price for the receipts
and the two reported neighbour counts in this test. Counting
intervals between successive receipts instead predicts all 147
answers. On 84 more releases the same observers miss 19 changes.
One more local clock accounts for all 19. These are comparisons
of returns on prepared routes. Proper time and the final law
remain open.

[Plan](GAPS_PLAN.md) · [Books and marks](gaps.json.gz) ·
[Native acquisition](acquire_gaps.py) · [Independent replay](gaps.py)

## What the observers share

On each opening, seed 1477 and placement zero, 4468 issues
through 4427 and 4471. No further grant or probe is needed.
The first two postings after launch give the answer. Two
receipts mean balance. Otherwise the payer of the first receipt
wins. The calculation below withholds that window.

A station starts at its first receipt from its parent and
counts receipts up to the first payment back. The parent
can tell from its own issues when it never called a particular
child. In that case enter zero without waiting for a silent
station. In the table each arrow names a payment back.

| Report | Local counts | Receiver of the return |
|---|---|---|
| Trip X | a at 4363, b at 4366 | 4366 → 4363 → 4452 |
| Trip Y | c at 4455, d at 4450 | 4450 → 4455 → 4452 |
| Deeper visit | h at 4405 | 4405 → 4450 |
| Reference | e at 4444 | 4444 → 4447 |

On one release the laboratory can compare these original
books. In a separate check register each adjoining pair of
readers in turn on matching copies. On the first two copies
4363 and 4455 respectively learn b and d. On the third,
4450 learns h. Each reported count agrees with the original
on its own copy. The opposite marks also agree. Each copy
keeps every signed payment word of the ordinary opening
through settlement. No one reader receives the whole table.

## Four releases suffice to exclude fixed prices

Keep $e=1$ and the ordinary return through 4405. Use the
following measured pairs for either X or Y.

| Pair | Main receipts | Neighbour count |
|---|---:|---:|
| A | 1 | 0 |
| B | 2 | 1 |
| C | 2 | 2 |
| D | 3 | 3 |

At 4468, **AD and DA** give an earlier reference.
**BC and CB** give balance. The sum of the two input
vectors in each group is $(4,3,4,3)$. Any affine score of
$(a,b,c,d)$ therefore has the same mean in the two groups.
Yet with a fixed ordered readout both earlier scores have
to lie strictly to one side of both balanced scores.
This is impossible, even with separate prices, a free
offset and an unknown balance width. Subtracting the
first mark at the main stations changes nothing. Both
first marks are zero.

The result concerns this use of the counts to predict a
common comparison. A change of threshold between trials or
a price for visiting a neighbour at all is outside the class.
There is a useful control with a different cut. Read each
settled book up to its first issue to the stated parent,
even if that payment belongs to later traffic. On every
copy checked, this replaces every zero by one and leaves
positive counts unchanged. The native acquisition checks
this after settlement. An affine rule on these six new
counts works exactly. Subtract one at each station to get
the gaps below. This alternative needs the later payments.
It does not use total receipts at settlement.

The [earlier price bounds](RATES.md) concern different
preparations on the bounded Level 202 opening.

## What changes when a clock starts

The first receipt at a visited station opens an interval.
Only subsequent receipts finish intervals. Put

$$
G(n)=\max(0,n-1),\qquad
X=G(a)+G(b),\qquad Y=G(c)+G(d)+G(h),\qquad R=2+e.
$$

Predict the sign of $R-X-Y$. A negative value gives the
reference from 4427 first, zero gives balance and a positive
value gives 4471 first. This rule takes no route settings.

**Why it works here.** Consider a finite tree excursion with one
unit entering from the parent and returning, traversing each
internal edge once each way. Each vertex receives once from
its parent and once from each child. Its $G$ counts its
children. The sum counts all internal edges once, so the
excursion uses $2(1+\sum G)$ payments including entry and
return. This argument also applies to a single leaf. Repeated
visits over the same edge or another unit entering the tree
would need a fresh count.

The opening gives just such excursions from 4452 through 4363
and 4455. All unlisted vertices in their trees are leaves.
Four payments lead from 4468 to 4452 and six lead back.
The composite uses $14+2(X+Y)$ payments. On the reference,
one receipt at 4444 gives 20 payments overall. A return via
4421 and a return via 4435 each add two, giving $14+2R$.
The arms share no intermediate station. Each unit advances
at every alternating service until the first return. This
explains the comparison without dating service visits.
Even the longest composite pays back to 4452 by payment 28.
If the reference finishes early, the next payment from
4468 goes through 4475. Its first eight steps avoid the
trees, long enough to keep the counts intact.

## A missed interval changes the conclusion

| Panel | 4427 first | Balance | 4471 first | Misses omitting G(h) |
|---|---:|---:|---:|---:|
| Original | 69 | 28 | 50 | 0 |
| One extra interval | 38 | 3 | 1 | 9 |
| Two extra intervals | 41 | 1 | 0 | 10 |

With $(a,b,c,d,e)=(2,1,2,3,3)$ the five local books and the
first two pairs of marks agree for all three answers. At
4405 the counts are one, two and three respectively. On the third
registration 4450 reads that count as a mark on its last
receipt before paying 4455. Thus the same five stations can predict all
231 answers by comparing their ordinary signed windows
and **one delivered mark at 4450**. Use zero if the parent
never pays 4450. This needs just that registration on a
single copy per setting. No function of the five ordinary
windows and the first two pairs of marks alone can succeed.
This is a test of a withheld comparison. Some reporting
windows finish after the first return.

There is also a lower bound on separate reports. Have X,
Y and the reference each send one deterministic message
from their own part of the table, without seeing the other
choices. Across the tested product of menus, the seven X
choices give five different lists of outcomes against all
Y and reference choices. Two different lists cannot use
the same message. The eleven Y choices give seven lists and
the reference gives three. Reporting X, Y and R attains
these minima of **five, seven and three** possible messages.
The bound concerns this task alone. It does not fix a
unique clock or a duration in seconds.

## Replay

Run `python -IBS gaps.py` and `python -IB acquire_gaps.py`.
The archive keeps all active books through the later of
the third receipt at 4452 and the fourth posting at 4468.
The independent replay checks each posting through that cut.
Both receipt priorities and both traversal orders ran to
settlement. The decompressed SHA-256 is
`cbf6441d6e7cdcbcad3d360212be087d700a9851cefcad5fc202877506b9d9ae`.
