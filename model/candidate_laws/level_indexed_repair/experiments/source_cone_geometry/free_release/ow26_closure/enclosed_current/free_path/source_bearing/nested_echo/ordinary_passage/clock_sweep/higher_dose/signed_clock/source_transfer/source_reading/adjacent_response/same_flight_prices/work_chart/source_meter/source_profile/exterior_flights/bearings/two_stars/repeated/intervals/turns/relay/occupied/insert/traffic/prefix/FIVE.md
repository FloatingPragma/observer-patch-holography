# Can each observer date its own launches as well as receipts?

**2a and 2b · Level-indexed repair v0.1.** On the same [bounded Level 202 q97 preparations](PAYER.md), 16 can send two payments to 33 with exactly the same local history through the second launch on two copies. Yet the proposed correction at 33 assigns a longer interval to their arrivals on one copy. If the launch interval comes from 16's record, **the change in travel time between these two payments must differ between copies** under that correction.

A smaller change to the receipt rule removes this conflict. Correct only payments from 52. This gives five local clocks that date **every operation** in 70 groups each on 54 histories. There is still a family of compatible travel times. The final law remains open.

## What 16 can tell at launch

Use the [first forks](replies.json.gz), with 16 and 33 registered. At U14 give one unit either to 54 or to 52, holding the balance until 16 gets the reply. Compare the next two launches from 16 to 33. At 33 the first intake has two arrivals either way. One comes from 16. The other comes from the chosen neighbour.

| Late, after the cut | Pay 54 | Pay 52 |
|---|---:|---:|
| Launch operations at 16 | 91 and 97 | 91 and 97 |
| Corresponding receipts at 33 | 83 and 88 | 83 and 88 |
| Report from 33 read between launches at 16 | 88 | 88 |
| Prior payments from 52 at the second arrival | 13 | 14 |
| Arrival interval with the [payer correction](PAYER.md) | 12 | $12+\varepsilon$ |

The direct payments match by door and ordinal. In each pair the opening and local supplies at 16 agree. Its operation codes and all its received foreign marks agree through the second launch. The preparation at the neighbours is outside this reader. The same comparison works on Early and at U8 and U60 on both arms. At U60 the two choices are two units at 54 or one each at 52 and 54.

Let A be the interval at launch and B the second flight minus the first. The arrival interval is $A+B$ in common units. A deterministic reading of 16's prefix gives the same A on the two copies. The table therefore requires a difference of $\varepsilon$ in B. Even unknown constant flight times chosen separately per copy would not suffice. The earlier order test let the dispatch dates move. It remains valid with that freedom. One could also give 16 another record or change the arrival rule.

The [separate registrations](THIRD.md#what-if-7-reads-the-report-instead)
explain why changing 7's second arrival date can preserve the gap between
16's two issues but still leave its first issue unresolved. We instead
keep 7's arrival from 16 fixed and restrict the correction at 33.

## A clock at the payer

Use the [same local grouping](PAYER.md) at 33 and 35. Number groups j, separated by a block of issues. The base period is 12. When the second receipt is from 52, assign it the usual phase 6.5 plus a correction. Use the [third payee's timing rule](THIRD.md#which-prices-can-coexist) with a positive gap h per issue inside an uninterrupted burst at 52.

The outgoing doors at 52 repeat in the order 35, 33, 79. If N is the number of earlier payments from 52 at the receiving door, the outgoing indices starting at zero are $3N,3N+1,3N+2$. Subtract one and multiply by h. Thus the correction at 35 is $(3N-1)h$ and at 33 it is $3Nh$. The difference of one h across 35 then 33 and two h across 33 then 79 then 35 gives the reversal in [the three comparisons](FOURTH.md). This is a choice of uniform issue gap and equal travel from 52. It replaces the previous half-step by one third of $\varepsilon=3h$.

Apply this correction **only to receipts from 52**. In particular 33 now dates both arrivals from 16 in the table exactly 12 apart. At 52 itself let r count all earlier issues since the cut. Its issue phase is $4.5+(r-1)h$. The receiver and sender can calculate their respective corrections locally.

## Five complete readings

These are supplied hypotheses about durations, tested retrospectively. Use the cut, openings and starting groups in the [reader](five.py). At 16 the second operation distinguishes Early from Late by code 5 versus 2. At 33 the second code is 1 versus 4. No other clock uses that distinction. Mark each new group when a receipt follows an issue. Group zero starts at operation 5 or 4 at 16 and 7 or 6 at 33, Early first. At 7, 35 and 52 start groups −1, −2 and −2 at operations 5, 4 and 1 respectively. Operation numbers start at one.

Add $12j$ to the phases below for $0\le j<70$. Take the receipt phases in order up to the number actually received. For 33 and 35 adjust the second phase only when the payer is 52. Take the issue phases by door in the recorded order. At 33 choose a positive gap g per consecutive issue.

| Observer | Receipts | Issue door 0 | Door 1 | Door 2 |
|---|---|---|---|---|
| 16 | −2, −1, then $+3g/2$ Early or $-3g/2$ Late | 3 | $1.5-g/2$ | 2 |
| 7 | 3, 4, 5 | 9 | 8 | 8.25 |
| 33 | 5.5, 6.5, 7.5 | 8 | $8+g$ Early or $8-2g$ Late | $8-g$ |
| 35 | 5.5, 6.5, 7.5 | 9 | 8 | 8.5 |
| 52 | −2, −1, 0 | $4.5+(r-1)h$ | same rule | same rule |

Every other operation is free subject to the same payment and local order constraints. In particular the comparison at 79 is a predicted arrival assignment. We supply no clock at 79. Neither the unobserved completions nor the duration parameters enter the local rules.

## What fixes the travel comparison?

Give each payment two comparison units of travel except on 16 ↔ 33, where both directions take f. To see where the entries come from, allow the last receipt at 16 offsets $+s,-s$ about its group origin. At 52 the next group begins with 33's payment at phase 10 relative to the preceding group. Thus 33 pays 52 at 8. On Early its next issue goes to 16. On Late it pays 16 **two issues before** paying 52. The corresponding arrival at 16 is in the next group. Hence

$$
8+g+f=12+s,\qquad 8-2g+f=12-s .
$$

This forces $s=3g/2$ and $f=4+g/2$. At 16 the issue to 33 therefore has phase $5.5-f$, just before the issue to 7 at phase 2. Their gap is $(1+g)/2$. The same gap g at both senders would require $g=1$, outside the region below.

**Exact range for this family.** The Late payment to 16 must follow 33's third receipt at phase 7.5 in group zero. Thus $8-2g>7.5$. On Early in the U14 fork with neither unit paid immediately, operations 393 and 394 at 33 are successive receipts in group 69. The first is from 52 with 61 such receipts already recorded. Its correction $183h$ must be smaller than one. Strict issue order supplies both lower bounds. Together,

$$
0<g<1/4,\qquad 0<h<1/183,\qquad 4<f<4+1/8.
$$

For sufficiency run `python3 -IBS five.py` here. It checks every corner of the closed rectangle allowing ties, and $g=1/6,\ h=1/4392$ with strict order. The [order calculation](common.py) matches the two ends of each payment. It adds the flight to an assigned issue to obtain the receipt date and requires agreement wherever both ends are assigned. It then propagates the remaining order constraints through settlement. This covers 107,126 specified operations and 2,482,662 deliveries on the [same 54 histories](PAYER.md#what-passed). Every interior point is an average of the four corners and the strict point with positive weight on the latter. The same average of all dates preserves every equality and makes every gap positive.

Even if one supplies $g=h$, every $4<f<4+1/366$ remains possible. An independent gap reading at 33 would determine f in this family. The range is conditional on the chosen phases, travel on other links and the group window. The books have yet to supply those rates as proper time.

At 16 the elapsed interval to the first reply is $10.5+2g$ Early or $10.5-g$ Late. At 33 the wait before replying is $2.5+g$ or $2.5-2g$ respectively. Subtracting gives the round trip $8+g$ on both. Reciprocity splits this in half. The origins and the group period come from the comparison. Each reader keeps counts from the cut and at 16 and 33 also remembers the second code. This gives no fixed bound on how far back a reading may depend on the journal.

The [seven-reader comparison](SEVEN.md) changes the receipt phases and admits a common issue gap. It gives a test using only elapsed intervals.

## A separate test at 79

We fixed the five formulas, windows and parameter checks on the 54 histories before applying them to the eight [U51 settings](THIRD.md). Their design and published answers were known. They pass unchanged across another 15,872 operations and 301,536 deliveries. Both short sources have the same records for this test.

At 79 start the group count at −1 on the first direct payment from 52 after the cut. For each further payment add the rise in the reported count divided by three, rounded up. This uses the [two or three receipts per intake](THIRD.md#a-rule-using-just-the-received-reports) on the same preparations. With N earlier payments from 52, use phase $6.5+(3N+1)h$. All 488 direct readings for groups 0 through 69 agree with 52's issue date plus two. We compare both the constant and the coefficient of h. The earlier receipts are needed for calibration. The tick at 79 alone misses the distinction between one group and two at tick 111. This checks which group the two observers agree on, leaving the price of a group open.
