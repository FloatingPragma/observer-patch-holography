# Which clock changes can occur without a payment coming in?

**2a and 2b · Bounded 1486, 10 funded.** Between receipts 1 and 22 at 40, observer 10 can point to **18 successive-receipt gaps** in ordinary priority and **21** in reversed priority during which no payment from 19 or 40 can be travelling into the other six workers. This holds in every ordering consistent with the signed payments. The result is one-way. Requiring silence in both directions leaves zero certified gaps.

## Follow the two ends

Use the [seven rounds](FALL.md) of the 104 contrast after first clearance. The segment starts with 103 additional units at 10 and no later grants. Pool the records of 3, 8, 10, 21, 23 and 38. Their only outside receipts come on 19 → 8 and 40 → 23. Count the eight observers' entries from one in this segment. Match the jth issue on each directed contact to its jth receipt. Order these ends and every worker's own entries. Take the transitive closure with no service dates.

Choose two receipts $a<b$ at 10 causally between the indicated receipts at 40. An inward ticket issued at $s$ and received at $r$ cannot overlap the open interval if
$$
r\le a \quad\text{or}\quad b\le s .
$$
Check **all eleven** inward tickets. If a ticket fails, one can impose $s<b$ and $a<r$ in the signed order. Neither edge alone makes a cycle, and a cycle using both would require $b\le a$ and $r\le s$. Thus some linear extension permits overlap. This tests exactly what the book order excludes. It does not prescribe a different repair schedule.

## Read the local clock

At 10 retain the [receipt counter modulo three](../../RULE.md#2a--local-measurements). Its answer advances by one per receipt. The table gives the longest certified ranges by **receipt number** at 10. Read every intermediate receipt, since after three steps the endpoint label repeats. A dash means no pair qualifies.

| Receipts at 40 | Ordinary at 10 | Steps | Reversed at 10 | Steps |
|---|---|---:|---|---:|
| 1–4 | 1–5 | 4 | 1–5 | 4 |
| 4–7 | 10–11 | 1 | 6–7 | 1 |
| 7–10 | 13–17 | 4 | 12–17 | 5 |
| 10–13 | — | 0 | 19–20 | 1 |
| 13–16 | 24–28 | 4 | 24–28 | 4 |
| 16–19 | 30–32 | 2 | 29–32 | 3 |
| 19–22 | 37–40 | 3 | 37–40 | 3 |

The gaps have disjoint interiors. Every certified range splits into certified adjacent gaps. Here all qualifying gaps in a round are contiguous. The [replay](quiet_cut.py) enumerates all 32 subsets containing 10 with 19 and 40 outside. No fixed subset improves any round. Only the stated six attain the total. Allowing a different boundary for each gap adds just 32–33 at 10, using 10 and 23 alone. That changes the region being weighed.

**Controls.** All failures for the six arise from 19's entries 4, 10 and 16, received at 8's entries 9, 27 and 45. Ignoring 19 admits every candidate gap. If both inward and outward working flights must be excluded, no subset certifies even one gap. The collector has no receipt book. Its energy cost is unrestricted here.

For the [eight parity flips](RESETS.md), take signed **entry numbers** $k-3$ to $k$ at 10. Six intervals pass the inward test under both priorities, ending at 21, 75, 117, 125, 148 and 175. The first two tickets from 19 above can overlap the intervals ending at 48 and 98 respectively. Do not add the two tests' costs across overlapping intervals.

Run **python3 -IBS quiet_cut.py** here. All 144 funded-at-10 books give the stated comparison for their priority. Some successive receipts are in one intake. Requiring an intervening issue at 10 leaves **15 gaps** in either priority. Distinguishable stops and elapsed durations need independent calibration. Earlier inputs, a stored programme or an unmeasured interaction across the boundary can still drive these changes. [Coverage test](COVERAGE.md)

Of those 15 gaps the last payer changes in 12 ordinary and 13 reversed. [Ten change in both](RESET_CLOCK.md). This gives a common binary detector on the signed receipts alone.
