# Timing the two resting captures

**2a and 2b · OW-03.** The [six steady releases](../portable/timing/README.md) time every measured P and S gap on both sets of paid preparations. The [second plan](SECOND_PLAN.md) also predicted four return readings. The original proof worked for **45 of 48** comparisons on the selected openings per mounting. On each blank it tried to separate two intervals that the books leave free. Adding those intervals before testing them proves the remaining three readings, with no change to the clock calibration.

[Reader](time_read.py) · [A and B receipts](second.json.gz) · [Earlier Y and H receipts](receipts.json.gz) · [Acquisition](acquire.py)

## Clock transfer

Start each free record at its local preparation cut. Count each directed contact from that cut at both ends. This convention supplies no common time zero. U (65180), P (65157) and S (65171) have no preparation payment on either apparatus. Each intake at U contains one payment from P or S, alternating for the first 22 intakes. P6 is intake 11.

Use the [original assumptions](../portable/timing/README.md#transferring-a-clock) separately on each bounded Level 202 mounting. Payments grouped in one intake share an arrival date. Handling depends on the sender and the set of incoming payers. Flight depends on the directed contact. These positive durations transfer across releases. With the six earlier controls unchanged, every two-payment return through P or S takes the same interval $\Delta$ across the first 21 gaps.

Allowing handling also to depend on the previous intake, the [two-control calibration](../portable/timing/memory/README.md) still proves equal intervals for **gaps 2–21** from the three clock books. This further check is retrospective. The first gap need not transfer. Both tests cover P5 through S10. The period is $T=2\Delta$ and a quarter turn or half turn per intake gives $\pi/T$ or $2\pi/T$ on the lowest nonnegative frequency branch. Neither a physical second nor the action scale is measured.

Both tests pass on all 24 free records per mounting for each apparatus, including the [failed Y and H phase comparison](PLAN.md). A common calibration therefore leaves the earlier phase misses in place. Reversing intake priority preserves the three clock comparisons. We check rather than assume reversal. On the second apparatus all 166 free books transform by reversing each intake and its slot numbering. On the earlier apparatus the blank on opening 71 has an exception at Y (65163) on both mountings. Its first compact entries are 4, 5, 2 versus 4, 3, 2. At an initially vacant receiver consecutive receipts before an issue need not make one simultaneous intake. We make no four-route claim for that apparatus.

## U's withheld receipts on the second apparatus

Take U's next payment to C from P6 onward and hide the rest of U's book. For each [specified path](../portable/timing/README.md#what-is-predicted), follow the next issue to the named neighbour. The predictor receives the other 30 books through intake 42. It checks that the final ticket is absent from the supplied U prefix. Its output is the intake at which U hears from C, conditional on the clock pattern continuing. The other books can include later events. This reconstructs one withheld reading and does not require an observer to forecast from earlier evidence alone.

| Opening | Prepared captures | Via H | Via Y | Via H, V, Y | Via Y, V, H |
|---|---|---:|---:|---:|---:|
| All six | Neither | 17 | 15 | 17 | 17 |
| 54, 71, 84 | Either one | 15 | 15 | 15 | 16 |
| 1, 12 | Either one | 17 | 17 | 17 | 18 |
| 3 | Either one | 15 | 15 | 15 | 17 |
| All six | Both | 16 | 16 | 16 | 18 |

These are measured intake numbers on both mountings and priorities. The 48 selected comparisons and 48 transfer controls per mounting contain only **48 distinct terminal tickets**, two per release. Every next ticket from C arrives later. The selections and prior exploration are recorded in the [plan](SECOND_PLAN.md).

## Why the blank stopped the original proof

The earlier reader checked the handling and flight sum on each path and the waits for intervening intakes separately. It stopped on the third path through H, V and Y on every blank. It could prove neither the eight passages alone priced at $4\Delta$ nor the one-intake wait at V priced at $\Delta$. It returned no certificate for that path. The other two paths ending at the same ticket already gave 17. The transfer controls had the same shortfall, 45 of 48.

At V (65166), label the relevant intake $j$. This is 13 on openings 54, 71, 84 and 3, or 12 on openings 1 and 12. V hears Y and H together, then hears only 65161 at $j+1$. That payer is outside the 31 books. V now pays Y. Give all handling and flights 1,024 units. Increase only V's handling after hearing 65161 alone to 1,025. Moving each such intake one unit earlier preserves all internal matches and leaves its issue time unchanged. The reader verifies ordered positive dates in both choices on the controls and the measured second apparatus. Thus the wait and the passage can change in opposite directions.

**Retrospective correction.** If Y receives the issue at intake $r$, add the two durations before comparing with the calibration.

$$
[t_V(j+1)-t_V(j)] + [t_Y(r)-t_V(j+1)] = t_Y(r)-t_V(j).
$$

In the signed path used to measure the wait, V's handling after 65161 has coefficient −1. The next passage contributes +1. The reader cancels these terms and reduces the whole path against the original six-control equations. The measured total from departure at U is exactly the number of passage pairs plus intervening intakes, in units of $\Delta$. All 96 comparisons now agree with the table. This proves the total on the stated domain. The separate durations remain ambiguous.

Run `python3 -IBS time_read.py` here. The standard-library replay checks both uncompressed archive digests, bounds each route search by the disclosed intakes, and reveals U's answers after computing the estimates. The route proof uses the original handling model. The previous-intake extension above applies to the three clock books.
