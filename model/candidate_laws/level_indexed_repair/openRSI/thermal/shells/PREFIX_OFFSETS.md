# Can a longer purchase keep the same clock comparison?

## Forecast before the native follow-up

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Use command,
shift and route zero, thresholds 113 and 118. Start each purchase on a
fresh copy after first clearance. Check both intake priorities separately
and repeat in reverse traversal. Grant only at 8 and 23. Compare 21
short purchases $(a,520-a)$ for $a=0,26,\ldots,520$ to the
[existing long purchases](crossed.json.gz). This follow-up checks an
exploratory recurrence calculation. The two short purchases with 78
granted to one side are already in the [crossed panel](CROSSED.md).

Expect every short purchase to restore the hands and give counts
$(L,R)=(36+6a/13,276-6a/13)$ at 19 and 40. For $a\le260$, add 520 at
23 in the longer purchase. For $a\ge260$, add 520 at 8. Expect the
complete signed books and **all** incoming reports of both endpoints
on the short purchase to be exact prefixes on the long one, in all
22 comparisons. In particular the same 156 receipts each on $(260,260)$
should recur on both $(260,780)$ and $(780,260)$. Expect 19's reports
2 and 149 at 40's receipts 7 and 153, and 40's reports 1 and 154 at
19's receipts 4 and 156, subtracting the opening counts.

The offset test first uses only the original records. The further
short copies test whether the same transfer assumption can hold again.

## Results

**Both endpoint books, including every delivered peer mark, agree
through the shorter purchase in all 22 comparisons at each priority.** The 21 short
preparations give 22 comparisons since the middle one occurs twice.
The [native follow-up](prefix_offsets.json.gz) reproduced the two earlier
short purchases. Reversing traversal reproduced the signed books and
reports. The two longer copies of the middle purchase impose the
strongest test. If the earlier matching local histories take equal
local intervals, one proposed stationary calibration requires a
**delay spread above 79 million** on a single contact.

[Acquisition](acquire_offsets.py) · [Exact checks](prefix_offsets.py) ·
[Separate clock tables](SEPARATE.md) · [Why order permits retiming](CROSS_DATES.md)

### Two comparisons fix both offsets under one delay assumption

Let k translate 19's local intervals to 40's, assumed stationary
throughout a purchase. The separate increasing squared responses give
$k^2=g^2(R+y)/(L+x)$ with fixed gain ratio g and $x,y>-72$ on the
original domain. Use two reports from 19. Date each at the receipt that
generates it and at its first delivery at 40. Write V for the span at
19, U for that at 40. With delays in 40's units, including processing,

$$ U=kV+d_2-d_1. $$

Compare two purchases. Assume that matching local prefixes give
identical local spans U and V. If the delay **difference** is unchanged
between the two purchases, k must agree. Absolute delays may differ
and the two messages need not have equal delays. This last assumption
holds, for example, if each delay is the sum of a purchase term and a
message term. The books alone supply neither assumption.

| Counts on short and long copies | At 19 | First deliveries at 40 | Consequence |
|---|---|---|---|
| (72,240) and (108,516) | 2, 71 | 7, 235 | $3y-23x=936$ |
| (240,72) and (516,108) | 2, 230 | 7, 72 | $3x-23y=936$ |

These are the two comparisons already in the original panel, with 78
granted to one side. Cross multiplication gives **$x=y=-234/5$**.
This is a conditional solution of the two equalities. On the
[four corners](CROSSED.md#a-test-of-the-common-zero) it predicts
$K_2/K_1=181/121$ for the squared ratio at $(192,264)$ relative to
$(192,192)$. Zero offsets give $11/8$.

**Controls.** Holding the grant at 8 fixed at a and adding 520 at 23
increases L by 36 and R by 276. Thus equal k requires
$3y-23x=23L-3R=12a$. A second distinct a already contradicts that
transfer. For example a = 130 gives $(96,216)$ and $(132,492)$.
The fitted offsets predict a squared ratio change by $15211/10011$,
where transfer requires 1. Extending the same formula down to the
new $(36,276)$ would cross the pole at $L=234/5$ and give a negative
squared response. These checks extend the domain to new preparations.
The next test needs only two original purchases.

### Two long purchases sharing 77 round trips

| Grants at 8, 23 | 19 | 40 | 21 | 38 |
|---|---:|---:|---:|---:|
| 260, 780 | 192 | 432 | 378 | 558 |
| 780, 260 | 432 | 192 | 558 | 378 |

Both contain the complete endpoint histories of the new $(260,260)$
purchase. Their rate ratios at 40 relative to 19 must differ for **any**
strictly increasing endpoint responses. Thus transferring equal spans
and an unchanged delay difference to these two long purchases fails.
The 19 reports 2 and 149 arrive at 40 on receipts 7 and 153 on both.

**Drop every bound on transit and handling.** On the same two long
copies, 21 and 38 have identical signed prefixes through posting 464
at each station. Matching directed payments by ordinal and carrying
forward the latest endpoint counts also gives identical incoming and
retained marks there. These relay marks are reconstructed from the
signed paths and the [opening](local_bill.json.gz). The replay checks
that the same reconstruction recovers the actual endpoint reports.

Count receipts from first clearance. For $i=0,\ldots,76$, use the ends
of these three intakes in order.

$$
 21[2+3i]\ \longrightarrow\ 38[4+3i]\ \longrightarrow\ 21[4+3i].
$$

The issue from 21 is at local posting $4+6i$, the turn at 38 at
$6+6i$, the issue back at $7+6i$ and the return at 21 at $6+6i$.
The directed ordinals match. Each return precedes the next launch.
The two priorities swap the order within some intakes. No duration is
assigned to an issue, receipt or service step.

Assume the same local intervals on matching prefixes at each station
and a positive affine comparison respecting this order in each
purchase. Allow free origins. Let q be the larger rate divided by the
smaller between these two purchases. Fixed station gains cancel. For
the common shift $x=y$, the shift at 21 and 38 is $3x/2$, so
$q=(558+3x/2)/(378+3x/2)$.

**A three-span test at 38.** Let $t_i$ date the turns at 38. Define
$D_j=t_{38+j}-t_{38-j}$. For $1\le j<38$ the interval at 21 from
launch $39-j$ to launch $39+j$ strictly encloses the turns defining
$D_j$ and lies strictly inside those defining $D_{j+1}$. Using the two
rates gives $D_{j+1}>qD_j$. Thus at 38 the **sum of the spans 4 to 7
and 229 to 232** must exceed $(q-1)q^{36}$ times **115 to 121**.
This uses order, without equal delays or matched starts.

| Squared response | q | Required ratio of spans at 38 | Required delay spread |
|---|---|---:|---:|
| Shift $-234/5$ | $271/171$ | > 9,247,799 | > 79,434,807 |
| Zero shift | $31/21$ | > 584,664 | > 5,351,075 |

### A local clock test without a separate oscillator

Inside **each** long purchase, 38 can compare three adjacent spans.
They are the turns $t_{67}\to t_{70}\to t_{73}\to t_{76}$, namely
receipts 205, 214, 223 and 232 at signed postings 408, 426, 444 and
462. Each span uses 18 postings after its starting cut. The words
match, including the payer and door labels and intake ends. At each
cut the next door is 1 with two units available above reserve. The
retained pair starts at $(255,258)$ and increases by $(6,6)$ per span.

The equality includes **402 earlier postings** per span. The replay
compares postings 7–426, 25–444 and 43–462. These memory windows
overlap. The three spans themselves share only their endpoints.
Subtract $(0,0),(6,6),(12,12)$ respectively from every reconstructed
incoming and retained pair, including the retained pair just before
each window. The results agree exactly, separately for each priority.
This identifies the same local door phase. It establishes no phase of
an independent clock.

A clock assigning a duration by these local data, insensitive to the
absolute posting number and the common shift of the reports, must give
the three spans equal duration within a purchase. This allows an
arbitrary function of the 18 postings and up to 402 preceding ones.
A clock carrying other memory or using an absolute count can differ.

**Across** the two different funding preparations, keep the earlier
assumption of equal local intervals on matching histories in fixed
units at both stations. The launch comparisons above expand the
middle span by one turn at each end three times. Thus

$$ t_{76}-t_{67}>q^3(t_{73}-t_{70}). $$

The local clock gives exactly three times the middle span. Both
$(271/171)^3$ and $(31/21)^3$ exceed three. Therefore neither offset
choice works with this clock and stationary transfer. No equality of
path delays was used. These are two purchases funded in full before the
measurements. No later funding choice or transfer from a delayed
preparation is needed. The books themselves leave the equal-duration
and stationary hypotheses open.

### Why one direction must have such unequal delays

Include all handling. Let C be the greatest ratio of largest to smallest
delay within one direction and one purchase over the selected rounds.
For $2m+1$ disjoint rounds with positive delays, **$C>2q^m-1$**.
Here $m=38$. This extends the [three-round test](TWO_RETURNS.md).

To see it, choose units and origins so the two translations of the turn
dates into 21's units are $t$ and $qt$. This is possible where the
two affine lines intersect since $q>1$. Index rounds from $-m$ to m.
Reverse the rounds, negate all dates and exchange launch and return.
Average with the original dates. The order and each ratio bound survive
since for fixed C they are linear inequalities. The middle turn is
now zero. In the averaged sequence the two directions have equal
minimum delays at a given rate. Denote these minima by l at 1 and h at q.

For $i\ge0$, return i is at least $qt_i+h$ and the next launch is at
most $t_{i+1}-l$. Iteration gives
$(q-1)t_m>(h+l)(q^m-1)$. Comparing the last forward delays at the
two rates gives $(q-1)t_m\le Ch-l$. Comparing the last reverse delays
gives $(q-1)t_m\le Cl-h$. Adding proves the bound.

A separate check on the same copies uses 13 exact reports and returns
$19[2+12i]\to40[7+12i]\to19[10+12i]$, $i=0,\ldots,12$. With the
fitted shift their rate contrast is $321/121$, requiring a spread
above 696. These are report paths. They establish no free light signal.

**Scope.** The large numbers are requirements of the proposed
calibrations. No independent duration or delay was measured. Changing
the timing of identical prefixes, allowing a nonstationary rate or
letting delays vary can change which explanations survive. The
first comparison to test is whether the three spans at 38 repeat
on the two funded histories and satisfy the indicated inequality.

Run **python3 -IBS prefix_offsets.py** here. With the simulator environment
**python -B acquire_offsets.py** reacquires and checks the archive.
