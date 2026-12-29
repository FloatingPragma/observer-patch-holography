# Which two changes met earlier?

At register 65183, even a complete list of payments gives
the same answer for a pair that met and two singles that
started separately. Its stored page distinguishes them.
**65277 wrote the page on receipt 12 for the pair and
on receipt 13 for the staggered singles.** The same
distinction survived a move to a smaller sphere.

These are results of [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](PAGES_PLAN.md) ·
[Reader](pages.py) · [Native runs](pages_run.py) ·
[Records](pages.json.gz) · [Size comparison](reach.py) ·
[Runs](reach_run.py) · [Records by size](reach.json.gz)

## 2a · What the two groups read

Reverse the first [loop](RINGS.md). Keep the source marks
fixed across the six launches. They label contacts in
the apparatus. No mark travels exclusively with either
moving change. The chart below gives register addresses
before rotation.

| Role | Site | Level 202 | Level 5 |
| --- | --- | ---: | ---: |
| Mark A | (−12,−9) | 64422 | 854 |
| Mark B | (−14,−7) | 65062 | 894 |
| First choice for C | (3,0) | 64128 | 2018 |
| Second choice for C | (−6,9) | 65350 | Outside the preparation |
| Further test of C | (4,2) | 64768 | 2028 |
| Writer W | (−3,1) | 65277 | 1641 |
| First reader U | (0,1) | 65183 | 2039 |
| Second reader V | (0,3) | 65166 | 1998 |
| Return reader Z | (0,0) | 65180 | 2034 |

U uses the fourth and sixth groups of receipts closed
by a payment, with the [six decisions](PAGES_PLAN.md)
fixed in advance of the native comparison. For example,
012 then 02 means two separate arrivals. It leaves
open whether the changes met earlier. U reads its page
for A and B, checks the writer and uses the receipt
number there. V reads the same page in its own book
and combines it with the return reported by Z.
These groups use different readers but share one writer.

Use all three rotations, both priorities for receipts,
both directions for the second loop and six launches
in the two absorbing Level 202 windows of radii 28 and 32.
The second window reverses the order of work and checks
the first. Count each setting once.

| C | Settings | Correct at U | Correct at V with Z | Withheld by both |
| --- | ---: | ---: | ---: | ---: |
| Absent | 72 | 0 | 0 | 72 |
| First choice | 72 | 72 | 72 | 0 |
| Second choice | 72 | 72 | 72 | 0 |

Without C, U, V and Z wrote their own pages at credits
19, 16 and 19. Neither reader accepted a local page as
a report from W. Those payments still distinguish four
classes. Left and right singles are tied, as are the
joint and staggered launches. The stored payment prefixes
at U, V and Z agree exactly within each of the 36 pairs
of each kind, including the marks. Their complete payment
books have matching digests through settlement in each
window. That equality excludes the separately stored pages.

## 1 · Why an extra mark lets the page through

Start with empty pages and at most one mark per register.
On a receipt the [service](../../../service.c) joins the
two sets of marks. On first reaching exactly A and B it
writes the receiving register and its own receipt count.
Only then does it copy pages still missing.

With A and B alone a payment carrying their page also
carries both marks. The recipient either has its own page
already or writes it before copying. Induction over the
receipts rules out any foreign page for A and B. A third
mark can prevent the local entry by making the union
larger than two. W must still reach exactly A and B,
and its page has to get through before another fills
the slot. Three marks suffice here. The lower bound
applies only to copying this page under these initial
conditions.

To check the copies, match the nth payment on each
directed contact to its nth receipt. Keep the prefix
through transfer 27 minus the site's contact distance
from Z out to distance 26. The furthest possible payer
is one contact farther out and pays before the receipt.
The retained prefixes therefore include every issue
needed by the recursion. Check the marks on every
visited payment. The reconstructed pages for U, V, Z
and W matched the settled entries in **864 of 864**
comparisons. The cutoffs at U, V and Z were their
receipts 19, 17 and 20.

A separate calculation on the A,B books tests possible
locations of C. Marks never select a payment. For each
prefix keep the set of sites from which C would have
arrived. Unite those sets at a receipt. On first seeing
both A and B, write locally for every site outside the
union. For each still empty slot inherit the payer's
entry, tracking whether W wrote it. Intersect the sites
giving W at U and V across all 72 settings. **14 of 545**
eligible sites on layer zero work throughout at these
cutoffs. This calculation selected (4,2) for the next
test. It leaves open later deliveries at other sites.

The laboratory also compared the records of the simulator.
Within each tied pair, hands, stocks and masks had matching
digests by the end of transfer 11, as did the subsequent
payment totals by direction. The counters could still
differ. The readers never consult these comparisons.

## 2b · Changing the sphere and checking the clock

Keep the first loop reversed and the second ordinary.
Use C at (3,0) or (4,2). Keep both priorities, all three
rotations and all six launches. Outside the stripes keep
one unit per working register and the original directions.
Use the same address rule, groups and writer counts
without recalibration.

| Domain | Prepared radius | Correct at U | Correct at V with Z |
| --- | ---: | ---: | ---: |
| Complete Level 5 | 15 | 72/72 | 72/72 |
| Level 202 windows | 15 | 72/72 | 72/72 |
| Level 202 windows | 26 | 72/72 | 72/72 |

The last row repeats 36 settings from the first test.
There were no missing or wrong answers. In both runs
of every comparison the full payment books at U, V
and Z agree byte for byte within the two tied pairs.
W's books agree from the first receipt carrying A
through settlement within each pair. The extra receipt
was already on the counter **before A arrived**.
From A to the joint reading W counts one or two further
receipts, 36 cases each in every row.

### An apparent factor of two reverses with receipt order

Looking back at the writer's books explains all the
one and two counts. Here the priority orders payers by
register number. Each entry below holds in all 36
settings with that priority. The two work orders agree.

| Domain | Increasing | Decreasing |
| --- | ---: | ---: |
| Complete Level 5 | 2 | 1 |
| Level 202 windows, radius 15 prepared | 1 | 2 |
| Level 202 windows, radius 26 prepared | 1 | 2 |

W gets one unmarked receipt and one carrying A in the
same group. It pays twice carrying A. Its next receipt
brings A and B together, and another issue closes that
group. Count from the receipt carrying A. If A came first,
the unmarked receipt and the joint one both count.
If A came second, only the joint one counts. Starting
at the end of the first group gives one further receipt
and two intervening issues throughout.

Thus the local order of two receipts alone explains
the apparent change with sphere level. The launch
detector uses the credit at the **second** group,
which survives this exchange.

The page distinguishes preparations through prior
activity. It gives no evidence that the clock rate
changed. The experiment establishes neither proper time
nor a stable species, electric charge, spin or mass.
The [opposed inputs](STORAGE.md) show how the extent
of the preparation can change a later reading.
The agreement across sizes concerns this prepared
signal alone. A larger excitation restricted to Level
202 remains possible.

## Replay

Run `python pages.py` and `python reach.py` here. To repeat
the settlements in the native environment run
`python pages_run.py` and `python reach_run.py`.
The uncompressed SHA-256 digests in that order are
`5bb79a2e9a7ca7f93ed36eac3883d89173df29ae8db6df23945bc2e2bf7bd3d6`
and
`f6cc5db3c34d91eb482d1702d6e09e6065f4cd477355b138d5d82204578bd9df`.
