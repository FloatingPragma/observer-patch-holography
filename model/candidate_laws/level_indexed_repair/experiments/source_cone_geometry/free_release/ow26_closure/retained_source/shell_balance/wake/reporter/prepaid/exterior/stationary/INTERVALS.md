# Which local receipt intervals can serve as clock standards?

On the three-grant B preparation, observer 30 sees one B interval fit inside one of its own. Then B sees **two** intervals of 30 fit inside one of its own. No positive choice of two constant receipt periods fits both observations. This tests whether every incoming payment can count as a uniformly spaced tick of a stationary clock.

Write B[2] for the second receipt recorded by B, counting from the beginning of donor funding. The two ends of each payment have matching marks in the local journals. Ordering the entries at each home and following a ticket from issue to receipt gives

```
30[1] → B[1] → B[2] → 30[2] → 30[4] → B[3].
```

If two successive receipts always span duration *p* at B and *q* at 30 in a common stationary time description, the first enclosure requires *p* ≤ *q*. The second requires 2*q* ≤ *p*. Even the weak inequalities exclude positive constant periods. An independently regular oscillator at 30 would therefore date B's second interval at more than twice the length of B's first, under strict precedence. B's first two receipts belong to source funding. Its third arrives during the later six-grant exposure.

There is a quantitative limit even when the two stationary sites have different constant lapse factors. At B, divide the duration of its later interval by the duration of its earlier interval. At 30, divide its first interval by the mean duration of its next two intervals. The product of these two ratios is at least 2 because B's later interval contains both later intervals of 30, and 30's first interval contains B's earlier one. Each ratio uses one observer's durations, so its constant conversion from chart time to local time cancels. At least one of the two ratios must reach √2. The books leave open which observer would see that variation with an independent clock.

The same two enclosures hold when all nine grants are admitted together on the B arm. Observer 20's first science turn changes under that control. At budgets zero to two and in the C reversal, B has at most one receipt in the combined books. Those arms have insufficient intervals to measure a reversed clock response. The measured inequalities establish variable payment cadence somewhere in the B/30 pair. The [stationary optical example](README.md) reproduces them with ideal clocks of equal rate.

## Can sender 16 and detector 20 themselves keep equal receipt periods?

A single calendar fits the unmarked and marked records at all four budgets on both arms and the two simultaneous admissions. Assign date *i* + 3/2 to receipt *i* at 16, and date *j* to receipt *j* at 20. On B3 that gives 16 the dates 2.5 and 3.5, and gives 20 the dates 1, 2 and 3. On C3 and the blanks, 20 has only its first receipt.

The [reader](intervals.py) explicitly fits every matched payment between these dates. It uses the same resting positions and direct signal speed on every arm. A direct signal needs 1/8,192 of one receipt period to travel between adjacent positions in the construction. Source funding finishes before the later science exposure in the separated runs. Each station can wait before paying again. Every local issue, delivery and payload agrees with its journal.

These dates exhibit one feasible reconstruction. They supply a common rate with a fixed choice of origins for the two named stations. To distinguish a gravitational clock-rate difference in this preparation, observers would need an independently calibrated interval at both emitter and receiver on each arm, linked by controlled signals. A detector turn and successive payments alone still allow the equal-rate reconstruction.

Run `python3 -ISB intervals.py` in this directory to check all 18 runs.
