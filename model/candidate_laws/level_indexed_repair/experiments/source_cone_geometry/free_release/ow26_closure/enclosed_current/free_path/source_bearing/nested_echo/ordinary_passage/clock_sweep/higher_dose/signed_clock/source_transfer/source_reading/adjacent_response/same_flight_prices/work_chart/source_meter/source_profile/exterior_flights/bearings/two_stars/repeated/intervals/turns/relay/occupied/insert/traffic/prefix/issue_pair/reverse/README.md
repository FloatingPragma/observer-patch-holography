# Can 52 date the two returns as they arrive?

[One bit at 16](ADJUST.md) lets seven readers date both orders. [A remaining ambiguity](INTERVAL.md) changes two arrival intervals while keeping all their send dates fixed.

**2b · Bounded Level 202, q97, seed 1477.** The six payments in the [forward comparison](../RECEIVER.md) have six returns. At 52 the two returns arrive on consecutive receipts. Its entire saved journal is identical on Early and Late. Yet extending the common send spacing to the returns would require 52 to give that pair **two different intervals**, with the other calibrated gaps and directed flights held fixed.

## One comparison at 52

Use the [two short sources](../../THIRD.md), with one extra unit each at 52 and 54, independently released at U51 or U52 on 16's book. Hold the purchases fixed when comparing Early and Late. Register 52 with 79 on the same passive copies as before. Trace the six payments after U53 to the replies that follow those very intakes at 33, 35 and 7. The interval at 16 ends at U54.

| Extra unit at 52 | 52 hears 33, then 35 at its own receipt counts | Latest count from 79 at both |
|---|---|---:|
| At U52 | 177, 178 | 113 |
| At U51 | 178, 179 | 114 |

Changing that purchase is detectable. For each purchase timing the two openings give identical entries throughout the saved journals at 52 and 79. At 33 the order changes. On Late it sends to 16, 54 and 52. On Early it sends to 54, 52 and 16. Even 33's number of receipts since the cut at its send to 52 is **139** in both cases. This last comparison uses matched operations. The registration at 52 reads 79's count.

## What a clock at 52 would have to do

Use the proposed comparison units. Let $d_{16}$ be the interval from hearing 7 to hearing 33 at 16. At 18 take $d_{18}$ from 7 to 35. At 52 take $d_{52}$ from 33 to 35. For a directed flight $f$ define

$$
R=(f_{33,16}-f_{33,52})+(f_{35,52}-f_{35,18})+(f_{7,18}-f_{7,16}).
$$

Let $g_{33}$ be the time of sending to 16 minus that of sending to 52 at 33. Use the same first-minus-second order as in $R$ at 35 and 7. Subtract sends from arrivals and collect terms on each local clock. All clock origins cancel.

$$
R=d_{16}-d_{18}+d_{52}-g_{33}-g_{35}-g_7.
$$

In both cases 35 sends to 18 immediately before 52, and 7 sends to 16 immediately before 18. With equal positive send spacing $\tau$, the last three gaps sum to zero on Late and $3\tau$ on Early. Keep $R$ and $d_{16}-d_{18}$ fixed. Then $d_{52}$ must increase by $3\tau$. With $\tau=1/1536$ the required change is **1/512**. Any one answer from the identical journal must err by at least **1/1024** on one opening.

For reciprocal flights, even with fixed additive sender and receiver delays, $R$ equals the forward signed sum. Under the four clocks $d_{16}=d_{18}=2$. Thus the [forward value](../RECEIVER.md) requires intervals of $1538/1536$ and $1541/1536$ respectively. The difference test needs neither reciprocity nor a work ruler. Even unequal send spacings fail if $g_{35}+g_7$ stays fixed and 33 strictly orders its sends. The sign of $g_{33}$ changes.

The earlier fit leaves send times at 33 and 35 free. It survives. To extend it one could vary the other intervals, change travel or waiting, or supply 52 with an earlier distinguishing record. An inferred date after comparing journals is a separate possibility.

**[A correction at 16](ADJUST.md)** uses the second local event to distinguish the openings. All seven clock readings then fit the full order of these histories.

## Replay

Run `python3 -IBS check.py` here. The [audit](check.py) matches each directed contact by ordinal in the [62 lists](../receiver.py). There are 2,232 returns of each order at 33. For the [eight paired comparisons](../../third.json.gz) with both source copies counted, 57 pairs of arrivals each lie within the saved 300 operations at 52. These 456 comparisons include repeated prefixes. The test was chosen after inspecting the records.
