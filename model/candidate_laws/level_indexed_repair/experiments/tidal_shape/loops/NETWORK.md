# Can three neighbours predict the clock at 12 after a change of funding?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, q97, seed
1477.** On preparation B, eight local intervals from the first survey
would suffice to predict **102** intervals on the changed survey. The
first two gaps remain free. The readers need independent clock readings
at 5, 25 and 27 in both surveys, and the signs and peers at 12. The
archive supplies the words. It has no such calibrated clocks. The result
specifies a test of the instruments. The final law remains open.

Start with the [twelve buyers](SOURCE.md), seven units each. On a
separate copy of the same preparation move one unit from 46 to 14 as
in the [listener experiment](listener.py). Use ordinary receiving
priority. These are retrospective comparisons. The dates used to
check the reconstruction are constructed examples.

## The assumption that can fail

Match issues to receipts by direction and occurrence. For an issue
after a receipt, read the local word from the most recent receipt
through the issue, including every peer. For example, 12 hears from
27, pays 5, then pays 25. Assume the interval from hearing 27 to
the arrival at 25 repeats for that word. Within each release allow
a fixed flight time per direction and a wait per sender and word.
Across releases the flight time may change by a different constant
on each direction. The comparison only needs the *differences*
between word costs on one direction to repeat. Preceding issues
with no new receipt have free dates.

Use ordered dates in a common unit with arbitrary origins for each
observer and release. This is a proposed translation of the records.
The dates need no relation to the order in which the simulator
services homes. If the detector treats a block as a single event,
a comparison requiring distinct readings within it needs a finer
instrument.

**First test the unit.** On B, 12 pays 5, 25 and 27 after hearing
27 on three occasions. Each column gives the local receipt numbers
at the indicated ends of those comparisons.

| Reader | First | Second | Third |
|---|---:|---:|---:|
| 12 at launch reference | 156 | 159 | 162 |
| 5 on arrival | 153 | 156 | 159 |
| 25 on arrival | 104 | 105 | 108 |
| 27 on arrival | 105 | 108 | 111 |

The first two readings give one conversion per neighbour if their
differences are positive. Reserve the third. Equal duration per
receipt gives a second-to-first interval ratio of three at 25 and
one elsewhere. No constant unit conversion removes this discrepancy.
It recurs with the moved grant. This rejects the conjunction of
uniform ticks and the timing assumptions. For the forecast below,
units must already be known or calibrated on the first survey and
stable through the change. The unit test costs an extra interval
at 12 if needed.

## How to make the prediction

For each launch take $i$ to be the receipt at 12 and $p$ the
neighbour's receipt. One starts the launch and the other ends it.
For either orientation write $T_i$ and $U_p$ for the respective
clock readings. The signed difference $T_i-U_p$ is constant for
one word on one direction. For a repeat $(j,q)$ this gives
$$
 T_j-T_i=U_q-U_p.
$$
Join $i$ to $j$ with that difference. Check every cycle for zero
sum. A connected component gives all its readings relative to
the first one. The first B survey gives 13 components on 104
receipts. Twelve local intervals fix all 103 gaps. The changed
B survey alone gives 12 components on 105 receipts.

For transfer use just the following marks at 12 in the first
survey. Read differences from the first mark in each row.

| Preparation | Marks | Intervals supplied | Changed receipts | Gaps predicted |
|---|---|---:|---:|---:|
| A and C separately | 155, 157, 160, 171, 177, 185, 217, 226 | 7 | 107 | 104 |
| B | 156, 157, 158, 161, 169, 175, 220, 227, 240 | 8 | 105 | 102 |

For each word $k$ reached from a mark, store $b_k=T_i-U_p$.
In the changed survey compute $U'_q+b_k$ at a matching launch.
It differs from the wanted reading at 12 by one unknown constant
per direction. Take differences **within** that direction to join
more pairs at 12. Every receipt from the third onwards now belongs
to one component. The earlier two receive initial payments and
start no launch. Moving either a little together with its incoming
issue leaves every constraint intact.

The [reader](reach.py) takes no changed timestamps at 12 for these
predictions. With one additional preceding entry allowed in each
word, even supplying all the earlier dates leaves four components
including the first two singletons. This is a sensitivity test.
For imperfect clocks, bound an interval error by adding the two
endpoint errors. For a transferred edge also add the two old
contrast errors and a bound on their differential drift. Add edge
bounds along a path. Reject a cycle whose discrepancy exceeds that
sum. No physical error budget has been measured here.

There is a second protocol on B. Supply the entire first survey
and discard launches with words new to the changed survey. The
21 shared words cover 193 launches on six directions. Joining
within directions gives 187 differences. After connecting the
103 receipts, 85 redundant comparisons remain to check before
seeing any of the changed times at 12. These need not be
statistically independent. Even dropping both outgoing directions
to 25 and 27 preserves the prediction. Each of the remaining 17
words is indispensable in this restricted protocol. Deleting any
one from the full 21 disconnects the graph.

## Why fewer intervals cannot suffice

Fix all exterior receipt dates. Within one survey each component
can translate independently by a small amount. Move each incoming
issue to 12 with its arrival. Keep other issues fixed. Adjust the
wait after a displaced launch receipt by the negative displacement.
All occurrences of a word receive the same adjustment. No flight
needs to change. The [full network](network.py) supplies strictly
positive waits and flights with slack in every book. This makes the
independent small translations possible even with the remaining
observers included.

For two surveys let $a_i,c_j$ be the translations of the old and
new components. A word shared on direction $d$ imposes
$$
 a_i + h_d - c_j=0
$$
with one signed flight adjustment $h_d$ including any difference
in origins. These equations suffice locally too. Change each new
flight by the corresponding signed amount, then place the issue
that much earlier than its arrival. The change in wait agrees
between surveys for every shared word. Words occurring in just
one survey are free. Scale all displacements down to preserve
strict order. The same positive wait formula in the checker works
for both preparations.

Omit the two isolated starts in the changed survey. Let $M$ be
this matrix and $P$ its old and direction columns. For $n$ remaining
new components the dimension of possible new interval changes is
$$
 n-1-\operatorname{rank} M+\operatorname{rank} P .
$$
Indeed, project the null space onto the new coordinates by
subtracting the dimension of the kernel with all new coordinates
zero. Remove one common origin. Exact elimination gives eight on
B and seven on A and C. One old interval removes at most one
dimension. The table attains this bound for this class of clocks.

## The six returns at 12

The last two of the [six intervals](ANCHOR.md) have a special
property. Follow the receipts below on the original B survey.

| Home | 27 | 12 | 25 | 42 | 25 | 12 | 27 | 44 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Earlier | 203 | 253 | 182 | 136 | 183 | 254 | 204 | 149 |
| Later | 206 | 256 | 185 | 139 | 186 | 257 | 207 | 151 |

At the launch of each leg the home has exhausted its spendable
balance before the indicated receipt. Its very next entry pays the
next home. Both starts at 27 hear 46. The histories therefore
identify two repetitions of the same seven comparisons. The
separation stays constant under repeatable timing. In particular
the intervals 253 to 254 and 256 to 257 at 12 are equal. So are
182 to 183 and 185 to 186 at 25. With one more entry of memory
beyond the two preceding the issue to 42, the third preceding entry
at 25 differs. Adding one unit of wait for the second context
breaks the equality while preserving all 9,639 ordered entries.

This is the only linear identity on the six intervals in this
timing class. Even the narrower handling rule that uses the last
payer and issue number admits a five-by-five minor of determinant
one in absolute value. All six intervals can shift together.
Lengthen the flight from 25 to 12 a little and shorten every
response at 12 after hearing 25 by the same amount. All exterior
receipt dates stay fixed.

Can the wait forget the last payer too? On the separate six-buyer
B survey let $H(u,v,j)$ denote the wait at $u$ after hearing $v$
until payment number $j$. Sum the gaps after zero-based entries
28, 33 and 62 at 31, 33 at 46 and 30 and 32 at 71. Following
the matched issues back through 31, 46, 50 and 71 cancels every
flight. The [checker](network.py) reduces the sum to
$$
 H(31,46,1)-H(31,50,1)+H(46,31,3)-H(46,71,3)
 +H(71,46,1)-H(71,96,1).
$$
Ignoring the payer makes this zero. That contradicts three
strictly positive receipt gaps and three nonnegative issue gaps.
Ties within intakes can remove the contradiction.

Run **python -IBS network.py** and **python -IBS reach.py**.
The scripts verify the uncompressed archive digests. In the native
environment run **python -IB source_native.py** and
**python -IB listener_native.py** to compare both traversals.
The [relay bound](RING.md) uses the separate two-unit preparation
and needs no repeating handler.
