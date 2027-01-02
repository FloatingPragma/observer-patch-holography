# A joint price restores the square-root contrast on C and D

**2b · OW-26/27.** Use rows 1 and 7, C and D, of [the seven preparations](SEVEN.md). Keep the square-root rate contrast, with units chosen so that $x_C=1$ and $x_D=z=\sqrt{25/24}$. At each station date the first receipt after the opening cut by a fixed local duration, $31/12$ at 19 and $1/4$ at 40. Every subsequent gap costs one unless the opposite mark advances by three. In that case use the following price according to the **ending** receipt number modulo three, counted from the opening without resets.

| Station | 0 | 1 | 2 |
|---|---:|---:|---:|
| 19 | 3 | 1 | 1 |
| 40 | d | e | 4 |

Choose $e=(278/z-268)/3$ and $d=(142-8e)/43$. Both are positive. This choice was fitted to the two histories. It lets a mark advance change the cost differently at different phases.

Multiply the dates at 40 by the applicable x to compare in 19's units. In these units set the successive common purchase boundaries at integer multiples of 286 on C and 278 on D. Every receipt lies strictly within its own purchase. The intervals between corresponding receipts of consecutive purchases are exactly one period, except at 19 from the first two receipts of the first purchase to their counterparts in the second, each two units shorter. All 104 purchases at both priorities respect the paths carrying opposite marks, with each receiving date more than 0.19 units after the marked receipt. The remaining postings can be inserted in order as in [the endpoint comparison](MARK_PRICES.md).

The [replay](joint_prices.py) checks these inequalities exactly. With $1/z=24z/25$, every compared date is affine in z, so it suffices to check the two rational endpoints 1.02062 and 1.02063 bracketing z. This is a control for the two stationary rates and the order of the transfers. The proper times remain hypotheses.

## The fixed prices fail on all five other rows

Keep those prices and try the same square-root conversion $x=\sqrt{150/R}$ on the other five [allocations](SEVEN_PLAN.md). Allow fresh clock origins. Each line of the table gives a strict enclosure

```math
19[176]\ \longrightarrow\ 40[a]\ \longrightarrow\ 40[c]\ \longrightarrow\ 19[b].
```

| Allocation | a | c | b |
|---|---:|---:|---:|
| 2 and 3 | 139 | 274 | 360 |
| 4 and 5 | 136 | 244 | 336 |
| 6 | 136 | 430 | 590 |

The two end arrows follow from the carried counts. Yet in every case the elapsed price of the inner interval at 40, converted to 19's units, exceeds the outer one by more than 0.03. The replay bounds each inner price from below with rational intervals. This rejection uses no timing comparison of the purchase cuts. The [four-allocation bound](POOLED.md) covers even a refit of the entire table if the specified cuts also transfer.
