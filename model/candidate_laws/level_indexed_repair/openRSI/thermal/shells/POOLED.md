# Four preparations test every joint price of a door and a mark advance

**2b · OW-26/27 · bounded Level 202 opening 1486.** Use rows 1, 4, 6 and 7 of [the seven preparations](SEVEN.md), command, route and shift zero, thresholds 113 and 118, with [six purchases per row](SIX_CUTS.md). Count the receipts at each station continuously from first clearance. Keep the priorities separate. The same argument applies at either priority.

Give each station an arbitrary positive price for each **pair** consisting of the ending receipt number modulo three and the advance of the opposite mark from the preceding receipt. Transfer these prices across all four rows. This allows the price of learning something new to depend on the intervening issue. Allow arbitrary origins on every row. The same rule prices receipt gaps crossing a purchase cut.

Require a stationary conversion from 40's units to 19's throughout each row. Choose fixed units to make this conversion one in row 1, where $(L,R)=(198,150)$. In rows 4, 6 and 7 the totals are $(198,144)$. Suppose they give the same conversion z. Then

```math
z<56581/55446=1.020470\ldots<\sqrt{25/24}.
```

This excludes both square-root and linear rates for the joint pricing rule. The [two-preparation fit](JOINT_PRICES.md) demonstrates why transferring the prices matters.

**Four order premises beyond the delivered marks.** On rows 1, 4 and 6, the last receipt at 19 of purchase one precedes the first receipt at 40 of purchase two. Use the same comparison for purchases five and six on row 1. These comparisons use the complete-clearance protocol. Treat them as extra premises if only directed payment order is required. They do not require two clocks to start together.

[One comparison of cuts](ONE_BOUNDARY.md) suffices on the full 104 purchases. Even without it the delivered marks force a minimum delay on the reply from 8.

## The certificate

Use dates $a_i$ at 19 and $b_j$ at 40 translated to 19's units in that row. Each entry below gives $(i,j,w)$ such that $w(a_i-b_j)\gt 0$. Positive weights use the mark at 19, negative weights use the mark at 40 or the four clearance comparisons above. [The replay](pooled.py) checks them against the archive.

| Row | Comparisons |
|---|---|
| 1 | (22,19,238), (27,22,625), (77,46,340), (81,49,283), (198,151,−840), (990,751,−646) |
| 4 | (1158,850,332), (65,37,−11), (198,145,−321) |
| 6 | (1158,850,955), (198,145,−955) |
| 7 | (168,130,567), (1055,757,−567) |

Sum all thirteen terms. In each row the weights sum to zero, so both origins disappear. Count the gaps from receipt one to each named receipt. For prices indexed by phase 0, 1 and 2, within each phase advance 0 then 3, the coefficients in the sum are

```math
\begin{aligned} 19:\quad &(-62,-56,-67,-51,-72,-284),\\ 40:\quad &(18326,169743,158286,29783,140058,48011)\\ &-z(18000,166338,155121,29217,137255,47083). \end{aligned}
```

The initial advance of two at 19 has coefficient zero. The sum must be positive, hence at least one coefficient at 40 must be positive. The largest of the six ratios is $169743/166338=56581/55446$, as claimed. The weights were chosen after inspecting the records. The bound is sufficient for rejection and has no claim of optimality.

Run **python3 -IBS pooled.py**. Additional waiting at the cuts, a clock using earlier history, or a failure of stationarity or pooling is outside the exclusion. These comparisons do not measure elapsed time.
