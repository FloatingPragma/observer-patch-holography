# How fast does a new message travel?

An ordinary payment can repeat what its receiver already knows. Count a leg here only when **the receiver learns a bit it did not have before**. Give every other payment zero minimum travel time. Even this test rules out using the whole duration of a guided trip to price the travel time of every new message in a second experiment.

## One unit on the guide

On each of the [16 timed guides](../README.md), put independent labels at 1950 and 1947. With both present, the first payment conveys 1950's bit to 1947. The next carries both. Every relay beyond 1947 learns the second bit. On returning, 1950 learns that bit too. Across the 16 routes all **688 transfers** pass the first-delivery test. In the four label settings every signed entry after removing the labels agrees with the original timed book. With the launch suppressed the same pilots keep paying and no label arrives. Both collars agree. [Control design](PLAN.md) · [80 exposures](labels.json.gz)

Use the 48-leg trip through 189 on guide 4 with only that store occupied. The duration is 24 intervals on 1950's 1945 counter, so even the most favourable endpoint phases leave more than 23 periods between issue and receipt. The sum of the independently purchased 96-grant work lengths is below 39.045. If all elapsed time is travel proportional to that length, each work unit costs **more than 0.589 period**. The law uses labels for what the observer learns. They do not change the issue count or the reciprocal work purchases.

## Five first deliveries between two marks

Use the short prompt train on both Level 202 windows. F is 62737 and counts receipts from 63112. Its eighth and tenth marks are book entries 45 and 57. One request bit is written at F after entry 45. A reply bit is written at 62742 after entry 46. Each row gives one matched payment. An observer in the receiving column is also the next sender. All entry numbers start at one.

| Sender and entry | Receiver and entry | New bit priced here |
|---|---|---|
| F 47 | 62742 46 | Request |
| 62742 47 | 62739 45 | Reply |
| 62739 48 | 62748 48 | Reply |
| 62748 52 | 62739 49 | None |
| 62739 51 | 62742 51 | None |
| 62742 52 | F 53 | Reply |
| F 54 | 62832 54 | Reply |
| 62832 55 | F 56 | None |

The reader checks the directed ordinal, earlier words and authorship before each first receipt. Suppressing the labels preserves the signed traffic. The two return legs in the middle and the final return establish order only. **No clock payment is priced.** The five selected lengths sum to more than 4.084 units on each window. All fit inside two F periods, allowing a cost of **less than 0.48965 F period per work unit**. No clock at 62742 needs synchronization with F.

The bounds disagree at equal pilot units. If the five transfers each take at least their work price times the common conversion, and guide transit takes exactly that price, over 3.88 periods of the long trip must have a different cause. The comparison does not measure that remainder separately. It also allows different clock calibrations, different ranges or a distinction between traffic on an already active train and an isolated release. The labels and pilots are supplied. Learning a bit is an operational signal criterion. These records do not identify a photon or a gravitational delay.

Run `python3 -IBS read.py` to check the [ordinal comparisons](read.py), pilot controls and rational bounds. Replay the guide exposures in the simulation environment with `python -IB acquire.py`.
