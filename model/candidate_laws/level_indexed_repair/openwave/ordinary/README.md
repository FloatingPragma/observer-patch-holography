# A change of caller in an ordinary release

**2a and 2b · OW-03.** On two ordinary Level 202 releases, X and D agree on **four cycles** of a local signal. First D calls and X answers. Then X calls and D answers. Each observer sees the reversal in its own book. The work available to X alternates in step. A third observer, P, repeats its payment record twice per cycle. All three count six incoming payments per full cycle.

Use the [radius-44 openings](../../experiments/collective_current/phase_transport/radiated_phase/ordinary/README.md) with four units per worker and the original seeded doors. The [native acquisition](../../experiments/collective_current/phase_transport/radiated_phase/ordinary/acquire.py) settles the `blank` arm with no early payment, later funding or intervention. The sites come from the [prepared half-rate experiment](../../experiments/collective_current/phase_transport/half_rate/README.md). Here there are no prepared stripes. The interval was found retrospectively.

## Which observer calls?

Take X = 65180, D = 65171 and P = 65157. For $j=0,\ldots,7$ use the following directed payment ordinals, starting at one. Match each original at both ends. A mark is a receipt at X from P.

| Payment | Ordinal | What X records |
|---|---:|---|
| P to X | $746+j$ | Mark at credit $2235+3j$ |
| D to X | $744+j$ | Receipt at credit $2236+3j$ |
| X to D | $746+j$ | Issue two credits after the mark for even $j$, at the mark's credit for odd $j$ |
| X to P | $747+j$ | Issue at credit $2237+3j$, received before P sends the next mark |

For even $j$, D issues before receiving the paired payment, and X receives before issuing. For odd $j$, both local orders reverse. This establishes the two directed round trips without assuming lengths of ticks, a common clock origin or simultaneous events.

**What can X spend?** Before each mark X has one unit. On even marks it hears from all three neighbours before paying D, P and 65183. On odd marks it first hears only from P and pays D. The other two receipts then fund the remaining jobs. X has **three versus one** spendable units at the first issue. The total and order of payments to the three neighbours agree.

## What repeats?

Use the [compact slots](../../SPEC.md) with 0–2 for issues and 3–5 for receipts. Start each block with the indicated event and stop just before the next such event. These are the complete words on [the unmodified records](../../experiments/collective_current/phase_transport/radiated_phase/ordinary/ordinary.json.gz).

| Reader and start | Seed 1481 | Seed 1488 |
|---|---|---|
| X receives from P | (345201 324501) × 4 | (345201 324501) × 4 |
| D issues to X | (0513452 01342) × 4 | (03512345 0124) × 4 |
| P issues to X | 234501 × 8 | 203451 × 8 |

On seed 1478 at marks 1–8, P also gives 203451 eight times and X starts with 345201. X then **stays** on 345201. The repeated payer word and X's first block therefore do not force the reversal. P's repeated word changes at mark 754 on both positive releases. At 755 only seed 1488 still gives the predicted X block.

## Four entries suffice to keep one period

Can clocks give a common period to the two alternating readings? Assign a positive duration to each tick, from one receipt to the next. Suppose the tick length depends only on the last $k$ compact entries ending at the first receipt, with one rule per station across both releases. Use common units. Suppose delivery occurs a fixed interval after the sender's **last receipt** on each directed link. This includes the wait to issue.

Write $x_i$ for successive tick lengths at X starting at credit 2236, and $d_i$ at D starting at its first sending credit, 2229 or 2228 respectively. X receives from D every three credits and sends at gaps 1, 5. D receives from X every three credits and sends at gaps 4, 2 or 5, 1. Subtracting dates on the same link cancels its offset.

* On 1481, $x_1=d_1+d_2+d_3$, $d_0=x_0+x_2$ and $x_3+x_4+x_5=d_4+d_5$.
* On 1488, $x_1=d_2+d_3+d_4$ and $x_3+x_4+x_5=d_5$.

**Three entries cannot work.** The X histories give the same last three slots at ticks 3–5 in both trials. At D the suffix is 345 for tick 4 on 1481 and tick 5 on 1488. The equations would force tick 5 on 1481 to have zero length.

Also, without a memory bound, the product of the two clocks' longest-to-shortest tick ratios must be at least **6 on 1481 and 9 on 1488**. In each case one X tick covers three D ticks. One D tick covers two X ticks or three, respectively.

**A sharp example.** Take all X and P ticks to be one. The [four-entry rule](check.py) for D gives the repeating lengths $(2,1/3,1/3,1/3,3/2,3/2)$ on 1481 and $(1,1,1/3,1/3,1/3,3)$ on 1488. Put X's credit 2236 at zero, D's first sending credit half a unit earlier and P's first sending credit another unit earlier. The model gives **six time units per cycle**. All 32 named deliveries per trial arrive half a unit after the sender's last receipt.

These times witness compatibility only on the stated contacts. They were chosen after inspection. Already on mark 754 in both trials the same construction dates P's receipt of X's return half a unit **before** the sending credit.

## One more return changes the minimum from four to 57

Extend the table to $j=8$ and include P's next mark, ordinal 755. That makes **37 matched deliveries per trial**. Retain the positive ticks, one duration rule per station across trials and fixed offsets measured from the sender's last receipt. Here $k$ counts the raw local slots available to the rule, ending with the receipt that starts the tick. It bounds a suffix length. A clock with a separate stored phase or a different delay model may behave differently.

| X pays P, then P pays X | X sends and receives at credits | P receives and sends on 1481 | P receives and sends on 1488 |
|---|---|---|---|
| Ordinal 754 in each direction | 2258, 2259 | 2258, 2258 | 2259, 2259 |
| Ordinal 755 in each direction | 2261, 2262 | 2260, 2261 | 2261, 2261 |

For each trial let $b$ be the sum of the two directed offsets on this link. Subtracting the dates gives

$$
\text{X tick at 2258}=b,\qquad
\text{X tick at 2261}=b+\begin{cases}
\text{P tick at 2260}&\text{on 1481},\\
0&\text{on 1488}.
\end{cases}
$$

The receipt advancing P's clock on 1481 is the distinguishing observation. The extra tick is strictly positive. The inference uses only the matched record order and the offset hypothesis.

* **Offsets shared across trials.** X sees the same final 56 slots through 2261. Any rule reading at most those slots requires equal durations there. The table requires different durations. Hence $k\ge57$.
* **Offsets fixed within each trial.** At credit 2258 X has the same final 51 slots across trials. If $k\le51$, the first echo forces the two values of $b$ equal. The second echo then gives the same contradiction. Hence $k\ge52$ even when the offsets may differ. Both lower bounds survive allowing the local credit number as an extra input, since it too agrees.

### Clocks attaining both bounds

For 57 slots keep the earlier clock and offsets. Double X's unit tick when its 57 slots equal the word at 2261 on 1481. Double P's unit tick on suffix 0124 or 1204. No other tick changes on this interval. At D use the four-entry table.

For 52 slots start from those dates. On 1488 double every date and every offset. On 1481 leave the offsets fixed and change just these dates, in the same time units.

| Station | Credits | Amounts added to the dates in order |
|---|---|---|
| X | 2260, 2261, 2262 | 1, 2, 2 |
| P | 2260, 2261 | 2, 2 |
| D | 2253, 2254 | 1, 2 |

The [exact check](check.py) forms one dictionary per station from both trials together. Each 52-slot suffix gives one positive tick length wherever it occurs. Unseen inputs may take unit length. All 37 contacts agree under each construction. This proves sharpness on the named contacts. The clocks were fitted to these records, so an independent prediction still needs a further trial with a frozen rule.

## Exposure and limits

[Run](check.py) `python3 -IBS check.py`. Across the 16 original seeds, **7 of 14,958** overlapping eight-block windows alternate the two X words in either order. Only the two shown also repeat one complete P word. At D, between issues to X numbered 742, 743 and 744, the two intervals together contain six receipts, with two from X in the first interval and none in the second. This cue singles out the two positive seeds there. On the [translated opening](../../experiments/collective_current/phase_transport/radiated_phase/ordinary/independent_region/README.md) at the same ordinals it gives a false positive on 1479 and no true positives among the eight primary seeds.

The finite recurrence starts without a laboratory drive. Ordinary traffic through the surrounding region can still supply the rhythm. The records leave open which localized excitation persists at rest, whether an independently calibrated clock gives a rigid period, and whether that frequency predicts its rest energy.
