# Which branch could have delivered this report?

**2b · OW-27 · bounded Level 202 opening 1486.** Every payment into observer 40 comes from 23. Yet 40 can predict from its own received marks whether 10, 38 or both could have brought 19's new report to 23 in time. The other seven books check that prediction. This gives a routing measurement. Its three values alone cannot supply the [two pilot bearings](PILOT_BEARINGS.md).

Use the [crossed purchases](CROSSED.md) after first clearance, command, shift and route zero, thresholds 113 and 118. Grant Y to 8 and the rest of 1040 to 23 in a single batch. Take $Y=0,26,\ldots,1040$. Count each observer's receipts from this cut. Results below hold separately at either intake priority.

## Predict from 40 alone

At receipt j, subtract the opening 121 from the reported count at 19 and clip at zero. Start at zero. Keep one bit per receipt, whether this number **rose**. At each rise, use five neighboring bits.

1. Any rise at $j+2,j+4,j+7$ predicts **both**.
2. Otherwise rises at both $j-4,j-2$ predict **10 alone**.
3. All remaining cases predict **38 alone**.

This is retrospective. If the purchase has ended before $j+4$, predict both. Treat other missing bits as zero.

**Open the withheld books.** For a rise to i, start at 19's receipt i. Follow the first subsequent issue on each successive link, matching directed payment ordinals. Compare the [two simple paths](BYPASS.md) through $8,3,10,23$ and $8,21,38,23$. A detour back to the same station can be replaced by waiting there. Each branch reaching 40 at j qualifies. A tie leaves both possible. The replay also reconstructs *every* clipped report as the greatest i reachable so far.

| Purchase | Full windows | Both | 10 alone | 38 alone |
|---|---:|---:|---:|---:|
| 41 splits of 1040 | 2,896 | 2,649 | 4 | 243 |
| [21 splits of 520](PREFIX_OFFSETS.md) | 686 | 623 | 2 | 61 |
| [848 and 432](crossed_extra.json.gz) | 107 | 107 | 0 | 0 |

The first row gave the rule. It also passes all 3,060 rises there including the edges. We kept the rule fixed for the other budgets. The shorter endpoint histories overlap the long ones, so these are deterministic transfer checks.

**How much context?** On the same 2,736 rises at least eleven receipts from both ends, every contiguous window of eleven bits containing j admits identical inputs with different answers. Of the twelve alignments of length twelve, only $[-4,+7]$ works. Dropping any one of the five selected bits fails even with every other bit in that window. This tests fixed windows of rise bits without an ordinal or funding label.

For example at Y of 260 and 520, 40's signed entries and incoming reports agree through receipt 162. Both first deliver 19[155] at 40[159]. Via 38 it arrives at 159 in each case. Via 10 it reaches 160 and 159 respectively. Receipt 163 separates the accounts with raw reports 276 and 279.

## Control and preparation check

Give 1040 to 10 alone, then compare a fresh purchase of 130 at 8 and 390 at 23. Both endpoint signed books agree, with 96 and 216 receipts. Observer 40's reports agree through receipt 8. Both deliver 19[2] at 40[7]. The branch through 38 reaches 8 versus 7. The next rise comes at 14 versus 9. Applying the rule blindly gives both on the first purchase, a **wrong prediction**.

With budget 1040 and [full turns](GRANT_PAIR.md) among donors 3, 10, 8 and 23, 40 can check eligibility at clearance. Let m be the last reported count at 19 minus 121, and R the count of receipts at 40. Round m up to the first integer congruent to $-3R$ modulo 24. Accept if that integer plus R equals 624. This cannot give a false positive. The true count L at 19 has that congruence and is at least m. The balances give $L+R\le624$ with equality exactly for the 41 eligible splits. All 41 pass.

## Why the bearing still needs another reading

On [all 104 repeated purchases](WIDE.md) per setting, Y of 520, 780 and 1040 give 102, 86 and 72 fresh reports per purchase. **Every one admits both paths.** Even allowing a separate angle table per launch speed, reading direction solely from this branch set gives constant $q=K_2/K_1$. The pilot hypothesis requires

$$
q(x)=\frac{1+k_2(1-gx)}{1+k_1(1-gx)},\qquad x=R/L.
$$

For fixed $k_2>k_1>0$ and $g>0$ this decreases strictly over the admissible range. The three x values are $1,4/9,3/23$. A direction instrument must distinguish these settings in at least one speed channel. No elapsed time, free flight or physical angle follows from the route test.

[Replay](incidence.py) with `python3 -IBS incidence.py`. Uses the archived signed records without a new run.
