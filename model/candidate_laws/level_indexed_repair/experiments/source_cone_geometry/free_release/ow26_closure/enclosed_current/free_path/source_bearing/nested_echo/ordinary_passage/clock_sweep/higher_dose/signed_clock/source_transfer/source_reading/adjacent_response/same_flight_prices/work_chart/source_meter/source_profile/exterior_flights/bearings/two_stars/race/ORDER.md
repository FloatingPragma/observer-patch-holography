# What can a change of clock units leave unchanged?

**2a and 2b · [Pair 21](README.md).** Call 7's issue of ticket 54
to 18 event X, and 9's issue of ticket 26 to 18 event Y. Match by
sender, door and ordinal. Use the ordinary books here. The copies
with other registrations can disclose additional information.

## A comparison that survives every increasing clock change

The [reader](read.py) pairs each issue to its credit and follows the
only mobile unit. Each interior credit precedes the next issue in
that observer's own journal. The two resulting chains include

* after payment at 33, X → 18 at 104 → … → Y → 18 at 105,
* after payment at 52, Y → 18 at 104 → … → 18 at 105 → … → X → 18 at 106.

The first chain uses transfers 7 through 51 of the release. The
second uses 45 through 81. The endpoints alone establish arrival
order. The intermediate tickets establish issue order. Both claims
hold for any strictly order-preserving description of the indicated
events. Changing only the last two delivery durations cannot account
for the issue reversal.

This gives a small test of the proposed physical equivalence. If
we identified X across these preparations merely because 7's
journal matches, and likewise identified Y because 9's matches,
the combined order would contain X before Y before X. The two
preparations have different common records. No cycle occurs in
either history. Identifying copies of one original within a history
remains consistent.

## What a timing model must change

Consider any proposed translation of these events into units used
by 18. It need only apply to this comparison. Choose the interval
from receipt 100 to 103 at 18 as one unit on each arm. Let
$b$ be the translated issue of 7's ticket 53 minus that of
9's ticket 25. Those earlier tickets arrived at 103 and 100 in
both trials. Let $s_7,s_9$ be the translated sender intervals
from the respective earlier issues to X and Y. Then

$$
 b+s_7-s_9 < 0 \quad (33), \qquad b+s_7-s_9 > 0 \quad (52).
$$

This is subtraction within each description. No shared clock origin
is used. Holding the earlier comparison fixed rules out transferring
both elapsed intervals unchanged. Even if the earlier issue gap is
free, constant delivery per link within each trial would make the
arrival difference (7's arrival minus 9's) equal to $1+s_7-s_9$
in both arms if both intervals transferred. It has opposite signs.
These exclusions leave the frame translation, elapsed intervals
and time dependence of delivery individually undetermined.

**Why the earlier interval matters.** No independent pilot has
established equal physical duration for credits 100 to 103. As a
control, date receipt 100 at zero for this calculation and allow
103 to fall at one or three units. Advancing the arrivals from 7
by two and from 9 by four in both cases gives arrivals at 3 and 4,
then 5 and 4. These fit both arrival orders. In the second case
place receipt 105 at 4.5. Even a final delivery time of 0.1 for
each contact would respect the two displayed issue chains. This
example concerns just these comparisons. Dividing by the earlier
interval gives 2 and 4 versus 2/3 and 4/3. The normalized advances
differ, as required. The measured order leaves this account open.

As a separate numerical check, suppose the displayed credit
numbers give affine time on both clocks 9 and 18. 9 sends its
three tickets at 73, 76 and 79. Constant delivery predicts the
middle at the midpoint of 100 and 107, namely 103.5. The receipts
at 105 and 104 differ by 1.5 and 0.5 credits. With exact sends
and independent errors bounded by $e$ at each receipt, the
midpoint discrepancy can be at most $2e$. The two exclusions
apply for $e<3/4$ and $e<1/4$ respectively. Issue times
within a credit interval need separate bounds if the displayed
counts are only coarse readings. The causal order test above needs
no such interpolation.

## A control on the return alone

Suppose the matched first echo intervals at 7 have equal duration
in one proposed conversion. Charge each directed payment a fixed
positive duration and each intervening turn a nonnegative duration
depending on its incoming and outgoing contacts. Count the first
6 versus 80 payments through the return. Cancel identical terms.
The longer path has 74 surplus flights and 75 surplus turns. The
shorter has just one surplus term, the wait at 52 from 33 back to
33. That wait must equal the sum of all 149 surplus terms.

If the wait at 52 is a sum of incoming and outgoing prices,
the surplus turns from 33 to 79 and 79 to 33 there sum to the
two reversal waits. The surplus already covers the short reversal
before adding any positive flight. Thus separable waits cannot
give equal durations. Independent turn prices can pass this single
test. Assign every flight one, that short reversal 74, all other
waits zero. Both totals are 80. The example only fits the first
return. It leaves the issue-order test to be satisfied.

For the whole release the directed payment totals coincide and
ten turn occurrences on either side have different counterparts.
A survey using just those directed totals discards the comparison
that separated these preparations.
