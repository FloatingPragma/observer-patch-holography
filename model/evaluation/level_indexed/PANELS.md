# Which readers can recover total funding?

**2b · Shared history.** On Level 0 of level-indexed repair v0.1, six
readers suffice to estimate the total grant with bounded error wherever
the units enter. Under the mathematical rule without a journal limit,
five readers can miss an arbitrarily large change even
if they compare their entire ordered payment records.

Use the [contact chart](contacts.json) and the [ordinary service rule](https://github.com/muellerberndt/large-defect-collider/blob/87b8d947ec9a925f1cfc03938951d7f7b4cc3b9a/docs/kernel/level-indexed/kernel.js).
Settle four units per working register with any starting hands. Fix the
resulting hands and receipt priorities. Starting with one resident each,
add any nonnegative integer grants once, then settle. Readers know the
chart, priorities and cleared hands. They must infer the unknown grants
from their books from release through closure. Each reader
is a working register. It reports either counts by door and direction,
ordered debit sides and receipt slots, or those opcodes with their five
label bits. Exclude auxiliary pages, confirmations, the kernel's
`known` and `front` stamps and outside timing information.

## The panel theorem

The six boundary registers each have one door to collector 40, on side 1.
Each row gives a boundary register and its two working neighbours.

| Boundary | Lower neighbour | Higher neighbour |
|---:|---:|---:|
| 32 | 21 | 25 |
| 33 | 20 | 24 |
| 34 | 23 | 29 |
| 35 | 22 | 28 |
| 36 | 27 | 31 |
| 37 | 26 | 30 |

**A panel has bounded error exactly when it meets every row.** This holds
for all three reports. For terminal counts, let $m$ be the number of boundary
registers outside such a panel. The least worst absolute error over all
grants is $\min(m,5)/2$ units. Round up for integer estimates. Thus the
first column measures the total exactly. Either other column alone
achieves error at most $5/2$ with one receipt count per reader.

## 1 · What the payments force

A register pays from its surplus above one resident. Its hand gives the
next side and advances cyclically through 0, 1, 2. A legal payment order
run to exhaustion terminates. Otherwise a register paying infinitely
often would force infinitely many payments along a path to the collector.
The total grant therefore equals the total paid to the collector.

Terminal door counts are independent of legal order. Against any proposed
payment counts following the hands and leaving one resident each, consider
the first debit exceeding a register's proposed total. It has received at
most its proposed receipts, so has no surplus. Comparing two settlements
in both directions proves equality.

After clearing, the last paid side at every register points along a tree
to the collector. Each working recipient must pay later, so a cycle is
impossible. The same holds after a release. Retain the old arrow at an
idle register. A cycle using a fresh arrow would require successively
later payments around the cycle.

## Counting the loss

For each present boundary reader use its actual loss count. For each
absent one use a panel neighbour's receipt count from it. Let $C$ be the
sum. Write $h$ for the boundary hand and $j$ for the side paying the
chosen neighbour. The difference between loss and that receipt count is
the change in $f_j(h)$ during release, where

$$f_0(h)=-[h=1],\qquad f_2(h)=[h=2].$$

The brackets denote indicators. Check the three possible advances of
the hand. Thus total funding equals $C+F_{\rm end}-F_{\rm start}$, with
$F$ the sum of these functions over absent boundary readers. If $n_0,n_2$
count the selected sides, $-n_0\le F\le n_2$. For $m=6$ the lower bound
rises by one. Some last arrow enters the collector, so some hand is 2.
Taking the midpoint gives the claimed upper bound. Even without the
starting hands the raw sum for either neighbour column errs by at most five.

To see sharpness, choose a present boundary as root, or any boundary if
all six are absent. Point it at the collector. The interior 0 through 31
is connected in the chart. Choose a tree directing it to the root. Point
all other boundaries along side 0 into the interior.

This prescribed last-arrow tree can be reached from any fixed hands.
Let $A$ be working adjacency and $L=3I-A$. Its quadratic form sums squared
differences across edges and squares at the boundary, so $L$ is positive
definite. Take a positive integer vector $v$ with $Lv\ge3$ componentwise
by scaling $L^{-1}\mathbf1$ (a nonpositive minimum contradicts the equation).
Plan $3v_i$ payments at $i$, then up to two more to end on its prescribed
arrow. The required grant is payments minus receipts, at least
$(Lv)_i-3$. A settlement cannot exceed this plan. Any unused payments
would balance at every register, hence none could exit to the collector.
Each register with unused payments would retain its planned last arrow
among them, forcing a cycle. The plan is therefore exact.

Add one grant at every absent boundary except the root. Legally finish
the old payments first. Each extra goes straight to the collector on
side 1. The panel sees identical terminal counts for totals differing
by $\min(m,5)$, proving the lower bound.

## Missing a whole row

For any positive integer $K$, compare $3K$ units at the missing boundary
$b$ with $K$ at each neighbour. Pay $K$ full turns at $b$ first. This
leaves the second working stock and hands. Only the three doors out of
$b$ differ in terminal counts. The total difference is $K$.

For ordered records use actual alternating service. Add a common $B$
units at $b$ and $3M$ at each neighbour, with $M\ge B+3K+3$.
Both neighbours pay all three doors at each of their first $M$ visits.
Outside the row every payment therefore agrees in order by induction.
Each pair of lane visits gives $b$ two receipts and capacity for three
debits. If it receives first, its surplus $s$ changes to
$\max(0,s-1)$. If it pays first, it changes to $\max(2,s-1)$. After $M$
pairs the two surpluses agree. The extra $3K$ debits at $b$ leave its hand
unchanged relative to the other run and give each neighbour the $K$
units it lacked. All working stocks and hands agree, so the remaining
payment opcodes coincide.

For label bits, first consider keeping all three registers fully funded
forever. Each working neighbour of a register paying infinitely often
also pays infinitely often. By connectivity every directed working contact
recurs, so the five labels spread by union to every register in some
finite number $T$ of lane pairs. Choose $B\ge3T$ and increase $M$ accordingly.
Both finite runs follow that same opening through $T$. Every later payment
carries all five bits. The identical outside books force error at least
$K/2$ on one run. The [replay](panels.mjs) uses $B=120$, $K=257$, $M=900$.

Unbounded error refers to the mathematical rule. The kernel caps journal
size. The sharp finite errors concern counts alone. These comparisons
measure funding. Physical duration and the final OPH law remain open.

## Larger contact charts

The [ordinary releases](charts.jsonl) let us test the coverage rule on
two larger preparations, including the bounded Level 202 patch. Only
the coverage criterion transfers here. The sharp Level 0 error formula
uses its own six triples.

| Chart | Working registers | With collector doors | Minimum readers | Total | Reading | Error bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 0 | 38 | 6 | 6 | 114 | 110 | 6 |
| Level 4 | 10,200 | 120 | 120 | 30,600 | 30,588 | 70 |
| Level 202 patch | 6,426 | 326 | 246 | 19,278 | 19,216 | 412 |

Here the experiment starts at stock four. The excess over one resident
per register is the known test amount. A fixed reader panel must work
for arbitrary nonnegative opening grants on the same chart. If every
grant were already known to the reader, no measurement would be needed.

Make a row for each boundary register and its working neighbours. Let
$r$ count its collector doors. A panel meeting this row can count
the losses directly at the boundary, or multiply one neighbour's
receipt count from that payer by $r$. Each loss door differs by at
most one from the observed door, so the latter error is at most $r$.
Sum those bounds over the rows using indirect counts.

If a panel misses an entire row, the same construction at that
boundary works with $3-r$ working neighbours. Give each $K$ extra
units in the second arm. The difference in total is $rK$. Under
the common background each pair of visits takes surplus $s$ to
$\max(0,s-r)$ if receipts come first, or $\max(3-r,s-r)$ otherwise.
The same $M$ suffices for agreement. Both working graphs are connected.
The argument for full label propagation still applies.

The [reader](charts.mjs) finds both a covering panel and an equally
large collection of disjoint rows before seeing a single payment.
The disjoint rows each require a different reader, proving minimality.
On the patch the rows overlap. Counting boundary registers alone would
overstate the minimum by 80.

The data give the disjoint row indices, all rows beginning with the
payer, and the selected register, opcode, multiplier and count per
reading. The checker verifies the payment total and all fourteen native
field digests on each release. These minima concern the supplied
absorbing contacts. They say nothing about the complete Level 202
sphere, a physical boundary or the size of an observer's universe.
