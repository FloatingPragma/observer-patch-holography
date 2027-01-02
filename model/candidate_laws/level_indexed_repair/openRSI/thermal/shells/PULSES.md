# A regular clock at 40 with a local correction at 10

**2b · OW-27 and OW-26 calibration · opening 1486.** Observer 40 can keep equal receipt spacing through every settled continuation from either standard clearance under [ordinary service](../../../service.c). Observer 10 can use one rule across preparations if it distinguishes receipts from 23. This gives a control for the [uniform entry test](DRIFT.md).

At 40 count receipts $i$ from 23. At 10 count receipts $k$ from 23 and signed entries $m$ since the last such receipt. Start all counts at zero. The receipt itself resets $m$ to zero. Use dates in comparison units

$$
T_{40}=i-1/2+q,\qquad T_{10}=k+m/48 .
$$

The offset $q$ is one if 23's next issue at the cut goes to 10 and zero otherwise. Both standard commands start toward 40. At a different clearance the observers can compare the first signed issue at 23 to fix this phase.

## Why the full order fits

At 23 the issues cycle through 40, 10, 38. Exactly $i-1+q$ issues to 10 precede the issue to 40 for receipt $i$. Every path from 10 to this receipt passes that issue. Thus every predecessor at 10 has $k\le i-1+q$.

Every return from 40 must reenter 23. Its departure toward 10 either goes directly or through 38. Directly it gives at least receipt $i+q$ from 23. Before a departure toward 38, 23 has already issued that payment to 10. Even on the same visit, delivery completes before 38 can relay it onward. Every successor at 10 therefore has $k\ge i+q$.

**The gap bound.** Between two receipts from 23 at 10, including a possible prefix or tail, at most three visits of 10 can pay 23. Each forces at least one issue at 23 on its next turn, and every third issue pays 10. Since 10 pays 23 every third issue, at most 11 issues at 10 fit. Each intervening receipt from 3 forces at least one issue at the next visit of 10, with at most one such receipt per intake. Only the closing intake can lack this visit within the gap. Hence $m\le11+12=23$. This uses balances of at least one at clearance and ordinary alternating service.

Thus 10's dates increase and stay below $k+1/2$. All comparable dated pairs have strictly positive separation. The remaining finite events can be inserted in order between those dates. No service step enters either clock.

## A reset that fails without the offset

Starting on command one, grant 10 seven single units, clearing each time. Restart the counts and give 10 nine units together. Now 23 pays 10 first. On both priorities, the eleventh entry at 10 precedes the first receipt at 40. Their dates are $55/48$ and $3/2$. Dropping $q$ reverses their order.

[Replay](pulses.py) with `python3 -IBS pulses.py`. The reset uses the [service recurrence](warning.py). The independent order check propagates the latest dated predecessor along all eight signed books. It passes 288 [104 preparations](../../phase_marks/ENCLOSED.md) including both placements, 136 [fronts](FRONTS.md), 18 [both and two](BOTH.md) and 16 [drift](DRIFT_PLAN.md) histories. Across 86 distinct inputs the largest $m$ is 17. The rule establishes compatibility with order. Physical clock rates and transfer times remain open.
