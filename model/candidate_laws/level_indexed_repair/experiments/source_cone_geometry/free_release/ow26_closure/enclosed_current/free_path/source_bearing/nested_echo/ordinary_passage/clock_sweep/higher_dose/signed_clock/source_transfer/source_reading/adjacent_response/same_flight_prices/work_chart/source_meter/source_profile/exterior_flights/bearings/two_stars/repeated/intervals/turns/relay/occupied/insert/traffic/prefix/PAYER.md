# The next reply and the count of payments from 52

**2a and 2b · Same q97 histories, both arms and sender orders.**
The [reserved second reply](NEXT.md) was **139 after 136 and
140 after 137** on all 32 preparations. Observer 16 hears
it at its own tick 191 on Early and 190 on Late. A new purchase
between the replies changes neither answer.

## Which payment crossed the boundary?

We recorded both local journals at U33, U34 and U35 before
the next purchase. After clearance, the [native check](second.py)
compares each saved list with the final journal through the
same entry. Every entry agrees. The [archive](second.json.gz)
stores the three lengths and the longest list for each reader.
The passive registration maps 16 to index 0 and keeps 33 at 33.
The snapshots use existing entries without adding a new clock
or a sealing operation to the law.

| First payment to 54 | 16 hears at U33 | At U34 | At U35 | 33 receives the 35th payment from 54 at its own tick |
|---|---:|---:|---:|---:|
| Held back | 134 | 136 | 139 | 139 |
| Immediate | 134 | 137 | 140 | 137 |

Match the sender, door and ordinal at every exchange. On Early
the three reports from 33 use door 1, ordinals 52, 53, 54.
On Late they use 51, 52, 53. The 35th payment through door 0
at 54 reaches 33 in the **first** reply interval on the
immediate branch. The 36th then arrives in the second interval.
On the delayed branch the 35th arrives only in the second
interval. The match is by directed count. It makes no claim
that a particular inventory unit is a persistent particle.

At U33 we independently varied the units for 52 and 54.
At U34 we independently admitted another unit at 54 or waited.
After U35 we made up the balance to one at 52 and two at 54.
The second answer follows because the first payments leave
52 able to reach its second door and 54 receives three before
its next opportunity. All three sources pay 33 again. At 16
six ticks cover these two reports. At 33 five or six do.

## A comparison for four observers

Observer 52 sometimes pays 35 first and sometimes 33 first.
The [reversal](FOURTH.md) excludes a comparison based only
on their totals with stable flight times. Keep one more count
at each receiver. Let N be its **own previously received
payments from 52** since the cut. Read N before the first
arrival in each intake and hold it fixed for that intake.

Use the [three-reader convention](COMMON.md#two-choices-of-spacing)
at 16 and 7 with the common spacing of one. For the first arrival
in an intake numbered j use the following comparison dates.

    At 33     12j + 5½ + ε N
    At 35     12j + 5½ + ε (N − ½)

Add one per subsequent receipt in that intake. The index j
advances on three **local** issues. The stored starting groups
are the same at 7, 16 and 33 as before. At 35 the first intake
after the opening triple is j = −2. We impose the dates through
j = 70 there. This comparison changes the origin at 33 and
allows the spacing between its consecutive intake starts to
depend on the previous arrival from 52. The base period, starting
groups, flight prices and ε = 1/512 are chosen for the test.

**Why the sign matters.** In the three comparisons the differences
N at 35 minus N at 33 are 1, 0 and 1. Both receipts are second
in their intake. The predicted differences between the two dates
are therefore ε/2, −ε/2 and ε/2. The recorded issues at 52
have exactly those signs. For a common flight difference across
the three pairs the [order inequality](FOURTH.md#what-the-reversal-forces)
requires ε to be positive. With equal flights from 52, any
subtraction strictly between zero and one in place of the half
would preserve these three signs. The half splits the gap evenly.

The magnitude of ε needs an independent measurement. With the
chosen equal flights from 52 the proposed duration between its
two relevant issues is ε/2 on each of these occasions. On two
of them 52 makes another issue between the pair. This reading
is a prediction of the example. No clock at 52 was calibrated
to make that prediction true.

## What passed?

The [test](fourth_clock.py) applies the same formula without
refitting on both original arms, the first 36 forks and the 16
second-report settings. Both short preparations have the same
operation lists for these comparisons. The four histories used
to choose the correction are included in the 54. The 50 remaining
cases include the new native trials. The order check covers
47,926 specified receipt dates across 2,482,662 matched deliveries.

On every history the four clocks fit with flight 4 in both
directions between 16 and 33 and 2 on other contacts. Setting
the correction to zero or reversing its sign fails on the original
arms. The [same receipt-date test](COMMON.md#a-sharp-range-even-with-all-the-receipt-dates-held-fixed)
also works with 3¾ and 4¼ between 16 and 33. Both alternatives
have exactly the same receipt dates on each history, even for
readers without an imposed calibration. The dispatches can
still move. Prices at other contacts, the end of the calibrated
windows and every choice in the timing rule limit the inference.

The new count restores compatibility at four named observers.
It provides neither the physical time unit nor a unique range.

The [five-clock comparison](FIVE.md) also requires 16 to date its
launches from its own record. Two identical prefixes then force
a difference in travel under the rule above. Applying the correction
only to receipts from 52 permits a fixed flight on each link.
In particular, a rule using this count has to be tested on new
contacts and on an independent work or frequency reading before
using it to infer gravity.

Run `python3 -IBS fourth_clock.py` here for the complete order
check and the identities of the returned marks. Use
`python3 -IB second.py` in the native environment to regenerate
the second experiment and check every saved prefix after clearance.

[The third payee](THIRD.md) uses the count actually received at 79
to tell whether one or two runs at 52 separated the payments.

[Two sends at 16](issue_pair/README.md) test whether 16 can assign
their spacing from its own journal. Applying the correction only
to payments from 52 also lets 16 predict a date at 29.
