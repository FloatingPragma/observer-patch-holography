# What travels when a stationary reading controls a moving pair?

**Level-Indexed Repair v0.1.** Observer 62751 on a bounded Level 202
patch reads which of two inputs arrived. With the drive on, three
other observers read how many arrived. With either input alone, even
pooling their whole payment histories leaves the two cases tied.
The same first comparison works on a complete Level 5 sphere. The
two later gates there give different results.

This test uses a second arrangement of the [eight stripes](PROOF.md).
It gives a way to send a count. The drive already supplies the moving
pair, so the count leaves open whether the stationary pair itself
started moving. There is no calibration of proper time or measurement
of rest energy here. The final law remains open.

## 2a · Observer measurements

Each reader counts its own receipts, starting at one. A subsequent
issue closes a group of consecutive receipts. Write 02 for a group
paid by sides 0 and 2 in either order. The side numbers use the
prepared chart. The addresses below are register numbers at rotation
zero on the primary placement. One row names corresponding instruments
in two experiments.

| Reader | Chart address | Level 5 | Bounded 202 |
| --- | --- | ---: | ---: |
| Stationary S | (0,−2) | 1711 | 62751 |
| Upstream X | (5,2) | 1953 | 63131 |
| Approach Y | (2,2) | 1983 | 63111 |
| First gate M | (−1,2) | 2041 | 65153 |
| Second gate N | (−4,2) | 2039 | 65183 |
| Third gate P | (−7,2) | 1641 | 65277 |
| Second stationary reader | (−1,−4) | 1773 | 62731 |
| Extra branch | (−3,1) | 2045 | 65157 |
| Two rightward readings | (4,0) | 1703 | 63119 |

S reads neither input, A, B or both from the first group 0, 2, 01
or 12 respectively. Five more readers each distinguish two settings
from the side of their first issue. Together the six readers can
reconstruct the preparation using their books alone.

| Switch | Site | Level 5 | Bounded 202 | Off → on |
| --- | --- | ---: | ---: | --- |
| l | (−4,1) | 2034 | 65180 | 1 → 0 |
| m | (−3,0) | 2020 | 64130 | 1 → 0 |
| n | (2,1) | 1980 | 63106 | 1 → 0 |
| u | (6,3) | 1856 | 63124 | 2 → 1 |
| v | (7,2) | 1440 | 63228 | 1 → 2 |

At full drive all five switches are on. With both inputs present S
reads 12, 0, 12, 0, 1, 02. Switching off the drive leaves S reading
12, 0, 12, 0, 12, 0. X sees 012 ending at credit 4 for **all four**
full-drive inputs. Y sees three payers starting at 9 with any input
and two without one. At M, count the payers starting at credit 15
and subtract one. This gives A+B. The same rule at 21 and 27 works
at N and P on the primary bounded 202 preparation.

### Six predictions for all switch settings

Start three counts at \((r,g,e)=(A+B,u+v,u)\). In the following
order, each enabled deficit takes one from the first nonempty count
on its list. If none is available the deficit survives.

| Deficit | Order |
| --- | --- |
| n | e, g |
| m | r, e, g |
| l | e, r, g |

This is a formula for the final readings. No register executes
a choice between these lists. The first deficit can reduce g
only if u is zero. The last two use all other counts before g.
Consequently

\[
g=\max\{0,\min(u+v-n(1-u),\ A+B+2u+v-l-m-n)\}.
\]

Full drive thus passes A+B, while switching off the three deficits
lets both moving branches through even with A=B=0. The extra branch
then remains visible. This control agrees at the main gate while
disagreeing with the complete six readings.

| Output | How to read it |
| --- | --- |
| r | Two if (−1,−4) has 012 ending at 12. Otherwise one if S has 2 or 01 ending at 13, zero otherwise. Require a closed group through 13. |
| g | Size of the group starting at M credit 15, less one. |
| e | One if (−3,1) has 012 ending at 16. |
| Surviving n | One if (4,0) has 012 ending at 6. |
| Surviving m | One if (4,0) has 0 ending at 12. |
| Surviving l | One if (2,1) has 02 ending at 12. |

## 2b · Comparisons between readers

The [reader](transfer.py) extracts the settings independently of
the output groups. It checks every six-part forecast against the
same opening. These are comparisons of books after settlement.
No assumption that one observer received every other book is needed.

| Preparation | Cases | Six outputs agree | M agrees | N agrees | P agrees |
| --- | ---: | ---: | ---: | ---: | ---: |
| Complete 5, first panel | 188 | 188 | 188 | 147 | 95 |
| Complete 5, later panel | 116 | 116 | 116 | 93 | 53 |
| Bounded 202, first panel | 188 | 188 | 188 | 188 | 188 |
| Bounded 202, later panel | 116 | 116 | 116 | 116 | 116 |

The first panel per level covers all 128 settings at rotation zero
with increasing receiver priority. Twelve controls repeat at each
of the other five combinations of rotation and priority. The first
six-output reader got 159/188 on Level 5 and 188/188 on 202. It used
the group ending at 15 at (−1,−4), and looked through credits 13–16
at S. At (4,0) it used a singleton 0 ending at 15 for l. On Level 5,
94 cases had no group ending exactly at 15 at (−1,−4). The default
could still agree by chance. There were 20 wrong r and nine wrong l.
The earlier reader above was chosen on that first panel and fixed
before trying the remaining 116 settings at rotation one with
decreasing priority. These are fresh instrument configurations of
known inputs. The counts are exact for the listed cases and give
no sampling error estimate for other openings.

The separate full-drive prediction at the groups **ending** at
17, 23 and 29 was 12, a singleton or 012 for zero, one or two inputs.
It succeeded in 24, 18 and 6 of 24 comparisons respectively on Level 5
and all 24 at every gate on bounded 202. An exploratory test used
both inputs at full drive. Across four other Level 5 placements and
three rotations the three gates read the predicted two counts in
6, 0 and 6 of 12 cases. On the shorter 202 preparation at five
placements they did so in 15, 10 and 0 of 15. The primary placement
was chosen with pilot data.

For each of 156 positive M readings per level, match issues to
receipts by directed contact and ordinal. A chain of payments and
local book order links the last receipt of S's first group to the
last receipt of M's predicted group. This holds for N and P as
well on the primary 202 panel. Such a path allows influence.
It does not tell which input paid for a later issue. The starting
credits 15, 21 and 27 belong to different readers. Their differences
give no elapsed flight time.

## 1 · Why these counts follow from the substrate

The following calculation concerns a regular interior with the
listed traffic. The finite sphere readings above are separate tests.
Use sites with x+y congruent to 0 or 1 modulo three. Even visits
send along (1,0), (0,1), (−1,−1). Odd visits send along the opposite
steps. Use y modulo eight to select the first door h and ordinary
payment count c from each two-digit entry.

| Visit | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Even | 12 | 11 | 11 | 22 | 11 | 22 | 01 | 02 |
| Odd | 21 | 21 | 12 | 12 | 21 | 12 | 21 | 12 |

At calculation steps t congruent to 2 or 3 modulo four replace
\((h,c)\) by \(((h+c)\bmod 3,3-c)\). This pairs each visit with
its complement. Each ordinary incoming count gives the next
ordinary issue count, as can be checked on the four phases and
eight rows. The index t orders the calculation only.

Let \(b_t\) be the change in cumulative issues at the current
site, measured from the ordinary ending hand. The prefix of length
\(c+b_t\) in cyclic order from h replaces the ordinary prefix
of length c. Require both lengths in 0 through 3. At each destination
sum the changes of its three incoming bits to obtain \(b_{t+1}\).
This is a monotone rule for cumulative counts. It also suggests an
inverse search. We searched for a preparation which preserves the
stationary excess until the encounter, clears the drive by itself
and yields a double count at M. The finite verification below
requires no search solver.

To see why this works, the previous visit at that sender ended
\(b_{t-2}\) places ahead of its ordinary hand. The issue list
now starts at index \(b_{t-2}\) and ends just before \(c+b_t\),
using indices modulo three. Its change on each edge is the current
prefix change less the previous prefix change. Summing at a
recipient gives \(b_{t+1}-b_{t-1}\), exactly the required change
in its next issue count. This induction requires one retained unit,
no backlog, and every actual count \(c+b_t-b_{t-2}\) in 0 through 3.
The [tests](../../../../test_paired_clock.py) check actual issue
lists separately from the prefix calculation.

At t=−10 use the following changes for enabled inputs in bit order.
All other changes start at zero.

| Bit | A | B | l | m | n | u | v |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Site | (−1,−2) | (0,−3) | (−4,1) | (−3,0) | (2,1) | (6,3) | (7,2) |
| Change | +1 | +1 | −1 | −1 | −1 | +2 | +1 |

The first actual visit is t=−8. Start the even and odd hands ahead
by \(b_{-10}\) and \(b_{-9}\) respectively. Put
\(1+c+b_{-8}-b_{-10}\) units at each working even site and one at
each odd site. This redistributes a fixed stock on each geometry.
After opening the [ordinary service](../../../../SPEC.md) runs
without intervention.

For each of the 128 settings, `prove()` in [transfer.py](transfer.py)
checks the signed result at t=11. Put one unit at S if r is positive
and the second at (−1,−4) if r is two. Put g at M and e at (−3,1).
Each surviving n, m or l gives a negative unit at (10,0), (6,1) or
(4,0) respectively. The signed sum equals the initial signed sum.

On the repeating interior, over the next eight steps the part at
x≥4 moves three sites right, the part at x<4 and y≥0 moves three
left, and the remaining part returns. The check advances each part
alone at every phase, including the join. The returning part stays
at x≥−1 and y<0 with x<4. The moving parts therefore stay disjoint
from it on repetition. Translation by three preserves the chart
and the same eight steps apply by induction. The count check uses
two extra phases across the join for the old offsets. The proof
does not extend the finite experiment past its prepared traffic.

### Why two different inputs are indistinguishable downstream

Fix any of the 32 drive settings. Exchange A alone for B alone.
The only changes in the first three signed patterns lie at the
following sites, shown as the extra site for A or B.

| t | A | B |
| --- | --- | --- |
| −10 | (−1,−2) | (0,−3) |
| −9 | S | (−1,−4) |
| −8 | (1,−1) | (0,−3) |

At −7 the patterns coincide. The recurrence keeps them equal.
The prior hand still matters for actual payments. We can bound
the difference directly even if the exterior changes.

In all 72 matched comparisons per level exactly those five local
books differed among the recorded payment sequences. Thus even a
joint reader outside those five sites cannot recover which single
input was used from this payment channel. The opening reader S
can still do so.

For the full drive, the added excess from A and B together equals
the stationary pattern through t=0. Yet at t=−5 the drive already
has two counts at X with or without A and B. At t=0 and 4 a drive
deficit at (1,−1) meets a stationary count, leaving zero there.
The drive alone clears by t=5. This allows an account in which the
stationary inputs remove deficits that would otherwise consume
the moving branches. Tracking a difference between two openings
cannot establish that the same carrier accelerated.

### A control for the origin of the moving pair

The full opening without the extra turn has mask 127. Separate
the two inputs and deficits l and m (mask 15) from n, u and v
(mask 112). Through step 3 their signed changes occupy disjoint
sites. The update at a site depends only on the change there, so
the two sets of contributions add. At step 4 mask 15 is empty.
It stays empty. The later moving counts in the full opening
therefore agree exactly with mask 112, which has neither input.
The split is specific to the preparation. It holds for 95 of
the 128 masks through step 27. For example, with just l and u
(mask 36), the separate calculations already fail to add at step 3.

There is a direct check on the primary records. At rotation zero
with increasing priority and rotation one with decreasing priority,
exactly the same eleven masks give the same five gate books as 127
on each level. They are 112, 113, 114, 115, 117, 118, 119, 121, 122,
123 and 127. The [comparison](../../../../test_paired_clock.py)
uses every byte in the recorded prefix, including source bits.
Between 112 and 127, 185 of 201 books agree. S in 127 reads the
same book as S in 15. Thus the original inputs can control which
branches of the drive survive without becoming the moving branches
themselves. The exterior comparison below tests what extra reading
can reveal the choice of input.

### A payment test that covers arbitrary exterior traffic

Call the five sites a=(−1,−2), b=(0,−3), c=(1,−1), S and R=(−1,−4).
Here each entry gives the opening hand followed by the stock.

| Input | a | b | c | S | R |
| --- | --- | --- | --- | --- | --- |
| A alone | 11 | 23 | 04 | 01 | 21 |
| B alone | 02 | 03 | 03 | 21 | 01 |

These five settings hold for every drive selection. Keep the
exterior opening the same in the two cases. It can supply arbitrary
ordinary traffic. Each exterior neighbour can pay at most once
per visit. The conclusion concerns payment sides and order only.

1. In the first service a, b and c make identical external payments.
   In A, b also pays R and c pays S. In B, a and b each pay S.
2. S now pays a in A, and c then a in B. R has up to two exterior
   receipts. In A it first pays b and then spends those receipts
   from door 0. In B it spends just the exterior receipts from
   door 0. S and R finish with the same hands in both openings.
3. Register a spends the same amount in both cases. In A, b sends
   an extra payment to S before its common payments. In B, c sends
   an extra payment to S before its common payments. Both leave
   the same exterior issues. S receives one unit in each case.

All five hands and stocks now agree. Subsequent ordinary issues
depend only on those quantities and the incoming traffic, so
induction gives identical exterior payment records. The proof
allows an arbitrary common continuation. It does not erase the
books inside the five sites or cover extra messages reporting
their contents. The [direct check](transfer.py) enumerates the
two possible outside edges into R on the first service and five
into a, b, c on the next. All 128 subsets give equal exterior
transcripts and final hands and stocks. The next common arrivals
at R can be added to either result.

### Reading the missing bit with one turn

Advance R's ready hand once in both openings before service.
This changes which comparison the apparatus makes. Now R in A
pays W=(−2,−4) through door 0 first. In B it starts at door 1
with at most two payments. It cannot reach door 0 on this visit.
This distinguishes the outgoing edge for every exterior pattern.
Recognizing the visit at W from its book alone needs an extra
check. A missing payment by itself would leave no date.

On the primary chart W has two other payers on that visit and
then issues, so W can read the first closed group without a clock
from R. We predicted 012 in A and 12 in B. For each of the 32
drive settings at rotation zero and increasing priority, observer
1774 on Level 5 and 62734 on bounded 202 both read exactly those
groups. The original setting gave 12 for either input in all
matched controls. This one turn is sufficient to expose the input
outside the five sites. W reads a local difference. Following the
same excitation to a distant gate would need another comparison.

### Which input reaches the travelling gates?

With one turn, M distinguished the two single inputs in six of
the 32 drive settings. This observation suggested a second
calculation. Let G(r,l,m,n,u,v) be the formula for g above.
In the regular chart the turned count is

\[
g_{\rm turn}=G(AB,l(1-B),m,n,u,v).
\]

One can verify the identity without fitting the observer books.
Start with the three opening patterns and the extra turn at R.
For every active hand keep its displacement from the ordinary
hand modulo three. If the stock exceeds its ordinary value by d,
issue c+d times from the displaced hand. Subtract the ordinary
c issues edge by edge. The receiving differences give the next
stock changes. Advance the hand displacement by d. This follows
directly from ordinary service because every actual count stays
in 0 through 3. The finite calculation `turned_flight` checks
all 128 settings through the three gates, including the preceding
credit totals 14, 20 and 26 and the next intake sizes.

For a single input, A gives G(0,l,m,n,u,v), B gives G(0,0,m,n,u,v).
The distinction survives exactly when l is enabled and removing
it increases the main count. The six drive masks are 44, 52, 68,
108, 116 and 124 in the bit order above. At full drive the count
changes from A+B to B(1+A). In particular, A alone now agrees
with neither input. This makes the choice of detector part of any
identity claim.

We fixed this second formula before checking all 128 settings
at rotation two with decreasing receiver priority. W read 012
for B=0 and 12 for B=1 throughout, including the new cases
with both inputs and with neither. The counts below compare
the turned formula with the intake sizes at the same credits
15, 21 and 27 as before.

| Turned preparation | Cases | M agrees | N agrees | P agrees |
| --- | ---: | ---: | ---: | ---: |
| Complete 5, single inputs | 64 | 64 | 54 | 36 |
| Complete 5, further settings | 128 | 128 | 106 | 68 |
| Bounded 202, single inputs | 64 | 64 | 64 | 64 |
| Bounded 202, further settings | 128 | 128 | 128 | 128 |

The six settings pass a distinction between the two single
inputs to three successive receivers on bounded 202. On Level 5
the late gates again limit the claim. The prediction uses the
chosen drive and the changed apparatus. The result establishes
a response to that choice. It leaves replacement possible.

## Reproduce the comparison

Use Python 3.10 or later with assertions enabled in this directory.
The first command reads the archived books with the standard library.
The other four use NumPy and the native C kernel on Linux.

```sh
python transfer.py
python transfer_run.py
python transfer_run.py --test
python transfer_run.py --turn
python transfer_run.py --turn --test
```

The [preparation](transfer_run.py) places (−4,1) at home 1017
on Level 5 or 32590 on 202. On Level 5 the regular chart extends
15 contacts and the rest of the sphere retains the ordinary
one-unit opening. On 202 the primary runs use radii 54 and 58
with the actual collectors retained. Each recorded site lies
within 14 contacts, so the first 38 half-services cannot depend
on the outer edge. The shorter pilot places the chart out to 26
in windows of 28 and 32. The complete Level 5 runs check matching
final fingerprints under reversed traversal. The bounded runs
compare local words. Each run settles and verifies its recorded
prefix. There is no full Level 202 settlement here.

The first archive includes the exploratory trials. Each row gives
the level, rotation, priority reversal, switch mask, placement and
short-chart flag, followed by two settlement fingerprints, the
local words in sorted chart order and any differing repeat.
The reader uses only the payment operation and local side from
each word. SHA-256 of the decompressed bytes is

- [first panel](transfer.json.gz) `4a82646d1ec69ad27a50eb8cefc40a99834000b1bfb9e788d80a814212f71a76`
- [later panel](transfer_test.json.gz) `1748d7805b56b0ee34ba5e4e50a4e3439f72cf81966049b830f1e5aa31197a6a`
- [one turn](transfer_turn.json.gz) `daab40e7db6f4cf33b3ff0c2bc2139ede39087e5d7921a05e8817725774f8e5e`
- [one turn, further settings](transfer_turn_test.json.gz) `c9615b7c42fa26a8a8602ee21ff00b3b0dba185ba2e827914d9e5f613168e9ca`
