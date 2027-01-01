# Can a local clock distinguish the delays?

**2a and 2b · Bounded Level 202, seed 1486.** Across [160 releases](EARLIER.md), assigning a fixed positive duration to each kind of receipt contradicts constant transfer delay on the link from 19 to 8 if the same issue sequence at 19 always takes the same time. Another comparison recovers a common delay if observers can independently time specific intervals. It requires no shared time zero.

[Records](one.json.gz) · [Checker](alternating.py) · [Earlier timing convention](../INTERVENTION.md) · [Replay the clock test](https://ldc.floatingpragma.ai/?view=openwave&experiment=clock-prices)

## The extra receipt at 8

Count directed payments from 19 to 8. Use the ordinary priority, opening doors 00020101 in order 19, 8, 21, 38, 23, 10, 3, 40, the original single at 21 and 40 starting. Both choices of later grant at 60 give this comparison. Exclude the first endpoint and include the second. A number 0–2 is an issued payment through that door. A number 3–5 is a receipt in that slot.

| Payments | Entries at 19 | Entries at 8 |
|---|---|---|
| Third to fourth | 0 1 2 | 2 3 4 |
| Fifth to sixth | 0 1 2 | 2 4 |

Write $d_i$ for the proposed delay on payment $i$. If both intervals at 19 are equal, the difference of the intervals at 8 is $(d_4-d_3)-(d_6-d_5)$. With an additive clock assigning each entry type a fixed duration at 8, this equals the duration $q$ assigned to 3. Hence the range of those four delays is **at least $q/2$** when $q>0$. In particular one constant delay fails for that clock. A raw clock that counts receipts gives two ticks versus one at 8 and zero versus zero at 19.

The checker finds a repeated sender word with exactly one additional receipt in the receiver word on **160 of 160** records for 19 to 8 and 60 of 160 for 40 to 23. This excludes the joint assumptions even with different prices per worker and door. A discrete counter can still mark events. The calculation tests treating those counts as exact elapsed intervals. Sub-tick uncertainty, history-dependent timing or variable delay changes the inference.

## Two comparisons with no common origin

Use a common duration unit. In each of the following chains choose a payment on every arrow and match each issue to its receipt. The lists of contacts can run backwards in a local book. They need not be the itinerary of one signal.

$$
19\to8\leftarrow21\to38\leftarrow23\to40
\qquad
40\to23\leftarrow38\to21\leftarrow8\to19 .
$$

At **each sponsor**, take its receipt date minus its issue date across the two chains. These two local intervals must each link the sponsor's issue and receipt clock. Let $S$ be their sum. For each chain, at each interior observer subtract the date of the left contact from that of the right contact, keeping the sign. The two events are either both receipts or both issues. Let $I$ sum these eight differences.

For a common issue-to-receipt delay $d$, each chain contributes $d-d+d-d+d=d$ on the five links. Summing the two chains cancels all observer origins and gives

$$
S-I=2d.
$$

For unequal delays the same comparison reads the signed sum of the ten delays. If each of the ten local intervals has error at most $\epsilon$, the common-delay estimate has error at most $5\epsilon$. A change of rate within one book needs its own calibration.

## Which new reading could decide?

Use a trial calibration with a turn of 6,000 units. Give 40's working issues a lead of 2,000 at ordinary priority and 4,000 at reversed priority, subtracting one turn when 19 starts. At the sponsors and relays place issues within each group 250 apart. Place sponsor receipts half a turn after the corresponding working issue. At the relay, the next door 0 slot starting from the first issue of that group falls $3000-d$ after the sponsor's issue, whether used or unused. This is a different convention from the [previous test](../INTERVENTION.md).

For both $d=100$ and $d=200$ the checker constructs strictly ordered dates on every local book with every delivery at the stated delay. It keeps all sponsor dates, every receipt-to-receipt interval at every worker and both relays' issue intervals fixed. It changes each clock origin separately as a control. On the first record and the first payment on each arrow, $S=6000$ in both assignments.

| Assumed delay | Issue to 38 minus issue to 8, at 21 | Issue to 21 minus issue to 23, at 38 | $I$ |
|---:|---:|---:|---:|
| 100 | −9400 | 12100 | 5800 |
| 200 | −9500 | 12000 | 5600 |

Only these two terms of $I$ change. **Their sum must differ by 200** under the fixed comparisons above. Its division between the workers depends on the reconstruction. Repeat with the seventh and nineteenth payments and also with 3 and 10 replacing 21 and 38. All 960 comparisons agree with the identity under both assignments.

These dates are constructed witnesses. The outstanding measurement is the independent timing of these outgoing pairs together with the other intervals on the same scale. A fitted $d$ could include service. Run `python3 -IBS alternating.py` here.
