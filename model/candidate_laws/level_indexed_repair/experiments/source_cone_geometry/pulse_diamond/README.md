# How many agreed events lie between two timed payments?

Observer 45 issues consecutive payments three credits apart. On one source placement, observer 66 receives the first pair three credits apart and the next pair one credit apart. Pooling the observers' journals gives the earlier interval **194 shared payments** and the later one **343**. A shorter interval on 66’s clock can encompass more recorded events. [Two-clock pulse train](../../cut_variance/entropy_volume/clock_decision/pulse-intervals.json) · [All interval memberships](intervals.json.gz)

**2b · Consensus order.** Use both bounded Level 202 openings and all eight four-grant placements from the [active two-site probe](../../cut_variance/entropy_volume/material_probe/README.md). Ranks count issues by 45 to 66 after funding the probe. Start at the issue of one ticket and end at 66’s receipt of the next. Both endpoints count. Each home contributes the order of its own book. A working transfer joins its two observers’ entries by sender, outgoing door and absolute ticket number, with the payload checked at both ends. Nothing in the calculation orders unrelated homes by time. These are pooled comparisons through clearance. Neither 45 nor 66 alone reads all the books.

We reconstruct two orders. In the first, each issue and receipt is a separate action, with an arrow from the former to the latter. In the second, both halves identify one shared ticket and successive entries in each local book order the tickets. Both orders are acyclic in all 16 probe histories. In each, the interval consists of events reachable from its start that can also reach its end. A transfer to the unobserved collector has only one recorded endpoint. No such transfer lies in any of the 32 intervals. Disabling the passive reporter preserves every local door action on the first opening.

| Seed and placement | Ticket ranks | Credits at 45 | Credits at 66 | Local actions | Tickets with both actions inside | Tickets in the identified order | Homes at those tickets |
|---|---|---|---|---:|---:|---:|---:|
| 1500, 11 | 7–8 | 1930–1933 | 1961–1964 | 384 | 190 | 194 | 90 |
| 1500, 11 | 8–9 | 1933–1936 | 1964–1965 | 682 | 339 | 343 | 134 |
| 1500, 15 | 8–9 | 1933–1936 | 1964–1967 | 692 | 345 | 347 | 138 |
| 1500, 14 | 8–9 | 1933–1936 | 1964–1967 | 1,782 | 886 | 896 | 380 |

The last two rows have identical clock readings and different counts. At ranks 7–8, placements 2 and 14 have identical clocks and each has 163 identified tickets, but just 132 ticket identities in common. On the held opening 1501, placements 10 and 11 share all 596 identified tickets at ranks 8–9 and both clocks advance three credits. The held opening also illustrates why the endpoint convention matters. For ranks 7–8 on placements 14 and 15, identifying the two halves adds ticket (51,2,584) to the interval. Neither local action of that ticket lies in the separate-action interval.

## One source change, opposite count responses

On seed 1500, give each placement m weight (1 + tχ)/8, with χ the parity sign of the three variable switches and −1 ≤ t ≤ 1. All one- and two-switch marginal distributions stay fixed. The [shared source mark](../../cut_variance/entropy_volume/material_probe/README.md) has probability (1+t)/8. Its binary entropy increases near t = 0 with slope log(7)/8 nats. Directly averaging the identified-ticket memberships gives these exact means for the same exposures.

| Boundary pulses | Mean shared tickets |
|---|---:|
| Ranks 7–8 | 401/2 − 3t |
| Ranks 8–9 | 4245/8 + (105/8)t |

Thus neither measured cardinality stays fixed along this variation. The same increase in measured shared entropy accompanies opposite changes in two successive interval counts. The result tests a candidate for a fixed-volume reading on these histories. Treating either count as a physical volume requires a calibrated event density, regional identification and a geometric interpretation. The source-to-curvature and ordinary-coupling premises remain open.

Run `python3 -I -S -B read.py` here. The replay checks ticket matching, both orders, complete interval membership, the two clock controls, the two parity slopes and the held opening against the saved compressed receipt. [Reader](read.py)
