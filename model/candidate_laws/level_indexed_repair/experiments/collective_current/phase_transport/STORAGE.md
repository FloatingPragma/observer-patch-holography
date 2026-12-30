# Which signal leaves after the next encounter?

Six readers can predict when two later observers will
record an early payment. Each sees it in **36 of 540**
settled Level 202 openings. On the complete Level 5 sphere
the nearer observer still gets all 540 answers. The
farther one loses the calibrated pattern.

The effect depends on a prepared arrangement of payments.
It can retain several successive changes of order with
no further grant during service. A count of all the
payments after opening fails to identify the response.

These are results of [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](STORAGE_PLAN.md) ·
[Reader and finite checks](storage.py) · [Native runs](storage_run.py) ·
[Records](storage.json.gz) · [Change of radius](extent.json.gz)

## 2a · Six early readings

Prepare a main reading j from zero to four and a separate
bit b, initially zero or one. Send either sign, both or
neither. The signs denote an advance from the left and
a delay from the right, each prepared in two ways. The
detectors do not receive these settings.

A group consists of receipts with no issue between them.
Wait for the next issue to close it. A report of 02 means
a payment from each of sides 0 and 2 in either order.
The table gives the register numbers at rotation zero.

| Site | Level 5 | Level 202 | Read |
| --- | ---: | ---: | --- |
| (1,0) | 2045 | 65157 | First group |
| (0,−2) | 1931 | 64153 | First group |
| (−1,−1) | 1941 | 65171 | First group |
| (1,3) | 1995 | 65165 | First group |
| (2,−1) | 2023 | 64135 | Third group |
| (0,1) | 2039 | 65183 | Fourth group |

The first three reports in table order distinguish j.

| j | First | Second | Third |
| ---: | --- | --- | --- |
| 0 | 2 | 0 | 01 |
| 1 | 1 | 0 | 01 |
| 2 | 1 | 2 | 01 |
| 3 | 1 | 2 | 02 |
| 4 | 01 | 2 | 02 |

At (1,3) side 2 alone means b is set, side 0 alone
means clear. At (2,−1) a change from 01 to 0 identifies
the right input. At (0,1) a change from 2 to 02 or
from 12 to 012 identifies the left one. All 540 early
comparisons on **each** size recovered all four settings.

## 2b · Predictions from those readings

If the left signal arrives with j below four, add one
to j. At four, set the bit. If the bit was already set,
predict escape. Subtract one from j for a right signal,
including at zero. This order describes the outcome of
the joint launch. No external operation intervenes.

For example, start at four with a clear bit and send
both signs. Expect three with the bit set. Start at
four with the bit set and send both. Expect three again,
this time **with an escape**. Start at three with the
bit set and send both. Expect no escape or change.

For a second comparison of the local reading, let each
of the six take issues 13, 14 and 15. For each issue
report its door and the set of payers since the previous
issue. An empty set counts. Sort the three sets by
outgoing door. Calibrate on one calculated repeat of
each predicted reading, including −1 with either bit.
These give twelve distinct reports for the panel.

Use the same method independently with five other
observers. They also have twelve distinct reports.

| Site | Level 5 | Level 202 |
| --- | ---: | ---: |
| (3,0) | 2018 | 64128 |
| (2,1) | 2046 | 65158 |
| (−1,−2) | 1946 | 64140 |
| (0,0) | 2034 | 65180 |
| (2,4) | 2010 | 64786 |

Two more readers check the outgoing signal. The nearer
one at (3,3), 2026 or 64772, should report 02 in its
sixth group instead of 0 on escape. The farther one at
(4,5), 2006 or 64798, should report 012 in its seventh
group instead of 01.

| Test | Correct | Wrong | Unrecognised |
| --- | ---: | ---: | ---: |
| Level 202, five readers | 540 | 0 | 0 |
| Level 202, six readers | 540 | 0 | 0 |
| Level 202, either exit | 540 | 0 | 0 |
| Level 5, five readers | 0 | 0 | 540 |
| Level 5, six readers | 42 | 66 | 432 |
| Level 5, nearer exit | 540 | 0 | 0 |
| Level 5, farther exit | 0 | 0 | 540 |

The 90 settings include variations of the same inputs.
Three rotations and two receipt priorities give 540.
Each reduced apparatus was tested on 54 openings per
level. Neither removing the three changed doors of the
inner loop, removing the other replacements nor removing
both gave any agreed calibrated answer from the two
panels. The counts exhaust these cases. They give no
frequency estimate for unprepared traffic.

### Two further checks

Keep the same radius 15 of prepared traffic at both
levels. In the follow-up with rotation zero the contact
records at all fourteen stations agreed across levels,
**2,520 matched pairs of books**. This compares the
first 40 entries or the whole book if shorter, after
orienting the doors and sorting receipts within a group.
The two priorities are separate cases. The new reader at
(2,2) is 2043 on Level 5 and 65155 on Level 202.

| Domain | Prepared radius | Both panels correct | Nearer exit correct | Farther exit correct |
| --- | ---: | ---: | ---: | ---: |
| Whole Level 5 | 15 | 0/180 | 180/180 | 0/180 |
| Level 202 windows | 15 | 0/180 | 180/180 | 0/180 |
| Level 202 windows | 21 | 172/180 | 180/180 | 180/180 |
| Level 202 windows | 24 | 180/180 | 180/180 | 180/180 |
| Level 202 windows | 25 | 180/180 | 180/180 | 180/180 |

At radius 21 the eight exceptions all start at zero
with just the right signal. The five readers reported
−1 with the expected bit. The other panel withheld.
At (2,−1), only side 2 paid before the issue through
door 0 where the calibration calls for sides 1 and 2.
The comparison identifies a dependence on how far
the traffic was prepared. It cannot infer a scale
for an excitation from sphere level.

On every row (1,3) reported 12 in group five exactly
for escape. The new sender at (2,2) then read 02
instead of 2 in group six and issued through side 2
to (3,3). On all twelve escapes per row the fourth
ticket on that contact left at sender credit 10.
The receiver recorded it at credit 9 in six cases
and at 10 in six. This ticket establishes agreement
on the event. Subtracting these credits would give
two different answers for the travel time.

The first input comparison and the reading at (1,3)
are additional analyses of the planned measurements.
The matched extent and sender tests use fresh runs.
The full sphere follow-up repeats 180 initial settings
and checks the original books and settlement digests.

### When the late report loses the distinction

At prepared radius 15, could a different calibration of
issues 13 to 15 recover the prediction? Combine **all
eleven** reports. Give each level, rotation and priority
its own answer table. In every set of 90 openings there
are 24 different joint reports. Two are ambiguous, one
for each value of the bit. In each, seven settings call
for zero and two call for −1. Any single answer for
each report must therefore miss at least four of the
90 settings. This bound concerns those three issues.
The earlier entries remain in the books.

Look back at issues 8 to 10 for the five observers and
6 to 8 for the other six. These intervals were chosen
after examining the original reports. Keep the same
payer sets by outgoing door. Calculate the reports for
the 90 launches on the repeating preparation. The five
give 32 distinct reports, each specifying one predicted
pair of readings. The six give 40, each specifying both
the pair and whether to expect escape. The tables use
no level, radius or laboratory cutoff.

Both groups recovered the prediction on every original
opening with the complete apparatus. Removing the inner
loop left a recognised report for the five on 36 of 108
controls. The six rejected all 108. On the other two
reduced preparations neither group recognised a report.

Keep these tables for [four fresh tests](timing.json.gz)
at rotation zero. Each row repeats the same 90 settings
in both priorities. The nearer exit belongs to neither
group.

| Domain | Prepared radius | Both recover the pair | Six agree with nearer exit |
| --- | ---: | ---: | ---: |
| Level 202 windows | 16 | 180/180 | 180/180 |
| Level 202 windows | 18 | 180/180 | 180/180 |
| Level 202 windows | 14 | 180/180 | 180/180 |
| Whole Level 5 | 14 | 180/180 | 180/180 |

There were no missing or wrong answers. The comparison
predicts a separate detector reading without using it.
It assumes no time ordering between the panels and that
detector. Both groups can recover the forecast even
when the later cyclic reading fails. This gives no
evidence of continued storage beyond those observations.

## 1 · What is stored

Start with the [six stripes](MOVING_PLAN.md). Replace nine
first doors or counts as in [PATCH](storage.py). The three
sites (2,−1), (1,−3) and (0,−2) reverse the [paid loop](RINGS.md).
The other six include a transfer of one available unit from
(1,2) to (2,1). Only the even lane starts with spendable
units. The odd counts in the table are **predictions for their
first receipts**. Check them by incoming side, including
the neighbours of every replacement. The odd payments then
give each even station the complement of its first count
to three. Another two transfers restore the initial counts
and doors. This check is needed even for a change that
preserves the number paid by each sender.

For an earlier failed calculation the three even first
doors at (1,2), (2,1) and (0,0) were 1, 2 and 1 on the
original stocks. The first intake of (0,1) gained two
and that of (2,2) lost two. Treating them as unchanged
gave a later payment count outside zero through three.
The experiment uses the corrected opening.

### Predicting the response

Use the [signed advance](README.md).
At an even departure place the following relative counts.
Here j denotes the main reading and b the side reading.

| Site | Count |
| --- | ---: |
| (1,−1) | min(j, 2) |
| (0,0) | max(j − 2, 0) |
| (2,4) | b |

If the ordinary visit pays n sides starting at h, a positive
count pays forward from h + n and a negative one steps back
from the side just before h + n. Add the signed arrivals.
Call the resulting rows of counts p₀ through p₄. For
j from −1 through 4 and b either zero or one, p₄ equals p₀.

The change of door at the opening is p₂ on the even lane
and p₃ on the odd lane. The change of even funding is
p₀ minus p₂. The native experiment uses an independent
table of actual directions and stocks. Induction by
concatenating the cyclic payment lists gives the count
on each later visit as n plus the current advance minus
the advance two transfers earlier. Each count must stay
between zero and three. The two visits to a register in
a period together pay every door once.

The incident changes enter by the [two-contact launch](STOCK.md).
For the left use either (−5,−1), (−4,−1), (−3,0) or
(−4,1), (−3,1), (−3,0). For the right use the opposite
sign on (5,1), (4,0), (3,0) or (7,−1), (6,−2), (5,−2).
Their initial changes lie outside the nine replacements.
The calculation checks their first two transfers too.

After twelve transfers the signed counts at every site
agree with p₀ for the predicted result except for one
additional count at (3,3) on escape. That count continues
to (3,4), (4,5), (5,5) and (6,6), then follows the
[ordinary single route](RINGS.md) translated by (6,6).
After eight more transfers the route repeats translated
by (3,0). It stays outside the modified region.
This proves recurrence for as long as the regular
surroundings last. The calculation enumerates all 90
initial settings and checks the full local payment range
and the repeat. A finite sphere eventually clears.

### What the work comparison can tell

Let q be the opening door shifts including the launches,
as signed integers before reduction modulo three.
With L and R equal to one for an arrival on that side
and zero otherwise, their sum is 2(j + b + L − R).
The two parities have equal totals. The stock change equals
arrivals from the signed issue lists q minus q itself.

Write u and v for the settled issue counts by register
in the base and changed openings. Concatenation of door
lists makes u − q a clearing count for the changed opening
and v + q one for the base. Both are nonnegative. Every
positive shift is at most two and covered by the first
two visits of the base. Each negative shift is one step
back on the right launch and paid for on the changed
opening within the first two visits. Those visits lie
inside the prepared region.

A legal clearance uses no more issues at any site than
any nonnegative clearing count. At a first attempted
excess the sender has used its full allowance, and its
neighbours have supplied at most the receipts that
allowance assumes. It has nothing left to spend. Apply
this bound both ways to get **v = u − q**. Thus changing
the stored reading can shift how many issues remain at
opening even though the settled hands and stocks agree.
The full settlement counts and final door and stock
digests agree with this prediction in the main test.
For rotation zero the empty apparatus makes 181,509
issues on Level 5 and 230,485 in the smaller Level 202
window. With only a left input each makes two fewer.
With only a right input each makes two more.

These are readings of a prepared memory. The response
requires the surrounding traffic. The experiment gives
no free particle identity, electric calibration, proper
time, spin or rest energy.

## Replay

Run `python storage.py` here. In the native environment
run `python storage_run.py`, `python storage_run.py --extent`
and `python storage_run.py --timing`.
The original runs checked both work orders on Level 5
and the two absorbing windows of radii 28 and 32 on
Level 202. The first 7,020 protected book prefixes on
each level agree with the signed transfer calculation.
Protection means that the retained transfers plus the
maximum contact distance of the panel fit inside the
preparation. The laboratory uses that bound only to
check the reconstruction. The observers count receipts
and issues in their own books. The later readings at
radius 15 extend past the guarantee.

The SHA-256 values of the uncompressed records are
`5aa4a34828fec8caec7aa2f61ffc9d029cbf5171b405a35b26c9ba1bea4d890d`
for the main test,
`4ecc81623e9b8947c8232633ccdb019490546b46728cf70ef7f5c00a82fff265`
for the change of radius and
`493f7d81356c62643e25b6b9c4d091600ecd658f3f735ec8fc9fba4cb9028950`
for the earlier forecast.
