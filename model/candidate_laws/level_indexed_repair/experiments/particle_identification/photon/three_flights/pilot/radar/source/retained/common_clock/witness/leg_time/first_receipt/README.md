# How fast does a new message travel?

An ordinary payment can repeat what its receiver already knows. Count a leg here only when **the receiver learns a bit it did not have before**. Give every other payment zero minimum travel time. Even this test rules out using the whole duration of a guided trip to price the travel time of every new message in a second experiment.

## One unit on the guide

On each of the [16 timed guides](../README.md), put independent labels at 1950 and 1947. With both present, the first payment conveys 1950's bit to 1947. The next carries both. Every relay beyond 1947 learns the second bit. On returning, 1950 learns that bit too. Across the 16 routes all **688 transfers** pass the first-delivery test. In the four label settings every signed entry after removing the labels agrees with the original timed book. With the launch suppressed the same pilots keep paying and no label arrives. Both collars agree. [Control design](PLAN.md) · [80 exposures](labels.json.gz)

Use the 48-leg trip through 189 on guide 4 with only that store occupied. The duration is 24 intervals on 1950's 1945 counter, so even the most favourable endpoint phases leave more than 23 periods between issue and receipt. The sum of the independently purchased 96-grant work lengths is below 39.045. If all elapsed time is travel proportional to that length, each work unit costs **more than 0.589 period**. The law uses labels for what the observer learns. They do not change the issue count or the reciprocal work purchases.

## Five first deliveries between two marks

Use the short prompt train on both Level 202 windows. F is 62737 and counts receipts from 63112. Its eighth and tenth marks are book entries 45 and 57. One request bit is written at F after entry 45. A reply bit is written at 62742 after entry 46. Each row gives one matched payment. An observer in the receiving column is also the next sender. All entry numbers start at one.

| Sender and entry | Receiver and entry | Bit used for the price | Receiver’s first later issue (entry → peer) |
|---|---|---|---|
| F 47 | 62742 46 | Request | 47 → 62739 |
| 62742 47 | 62739 45 | Reply | 47 → 63116 |
| 62739 48 | 62748 48 | Reply | 50 → 62725 |
| 62748 52 | 62739 49 | None |  |
| 62739 51 | 62742 51 | None |  |
| 62742 52 | F 53 | Reply | 54 → 62832 |
| F 54 | 62832 54 | Reply | 55 → F |
| 62832 55 | F 56 | None |  |

The reader checks the directed ordinal, earlier words and authorship before each first receipt. Suppressing the labels preserves the signed traffic. The two return legs in the middle and the final return establish order only. **No clock payment is priced.** The five selected lengths sum to more than 4.084 units on each window. All fit inside two F periods, allowing a cost of **less than 0.48965 F period per work unit**. No clock at 62742 needs synchronization with F.

## How long can a relay take to issue again?

This retrospective comparison uses the published level-indexed repair v0.1 books. At each priced arrival the receiver's first later issue carries the selected bit. At 62739 this is entry 47, before the chain leaves at 48. At 62748 it is entry 50, before the chain leaves at 52. Other receipts can fall inside a wait. Each delivery counts once even if two bits arrive together. This order establishes neither what caused the issue nor whether its destination learned the bit.

Let s be the mean of these five disjoint intervals in F periods, K the sum of the five work lengths, and g a positive lower bound on transit time per work unit for the five deliveries. The train leaves after F's eighth mark and returns before its tenth. Hence **gK + 5s < 2**. The waits may differ and only F's marks need a period calibration.

On each guide, 1950 counts t marks from launch to return. Its 2t payments delimit m = 2t − 1 internal waits from receipt to first issue, 672 across the sixteen guides. Each relay’s first issue carries the bit it learned on arrival. The terminal receipt ends the trip. Let L be the route length and h the mean of its internal waits in F periods. Suppose transit on each guide leg takes exactly g times its own work length. Then elapsed time is T = gL + mh. With the 1950 pilot period r times F's, the free endpoint phases give r(t − 1) < T < r(t + 1). Only 1950's endpoint marks enter the time bounds.

**A common mean fails at equal periods.** If h = s, the train budget gives T < 2 max(L/K, m/5). This upper bound lies below t − 1 for both train windows on every guide. On the positive 4/2/189 route it requires **r < 0.83122** on either window. An independent lower bound of 0.83122 on r for that guide and either window would reject a shared mean, including one constant delay at every stop. Smaller r alone does not establish a fit. Whether a constant delay specific to one guide fits all its relay books remains open.

**Separate means at equal periods.** Every pairing gives 2L < K(t − 1). Thus mh > t − 1 − gL > (t − 1)(1 − gK/2) > 5(t − 1)s/2. Every guide requires h > (45/37)s, rising to h > (115/94)s for t = 24. These bounds also apply when s = 0. The service share mh/T exceeds 1 − 2L/[K(t − 1)], hence **15.95% on every guide** and **16.87% on positive 4/2/189** (over 3.88 F periods). If gL is only a transit floor, this is unexplained time above that floor. Extra transit can account for it, leaving the service mean undetermined.

**Four-wait control.** Taking g = 1/200 and h = s = 49/100 puts gK + 4s below two on both windows and gL + mh strictly between t − 1 and t + 1 on all sixteen guides. This checks sensitivity to counting the fifth wait in the aggregate inequalities. A dating of the complete books would require all their local orders. The comparison uses the supplied labels, pilots and 96-grant work purchases. A chain departure before the priced arrival, or revised work purchases that put the common-mean ceiling above the measured lower bound, would break the corresponding exclusion.

These records do not identify a photon or a gravitational delay. The final repair law remains open.

Run `python3 -IBS read.py` to check the [ordinal comparisons](read.py), pilot controls and rational bounds. Replay the guide exposures in the simulation environment with `python -IB acquire.py`.

[Follow-up with complete dates, different payers and a bound using only R’s clock](joint_dates/README.md)

The [two-way source clock](ruler/README.md) now places the repeated source intervals between paid receipts on 1950’s own clock and tests the travel price on the same apparatus.
