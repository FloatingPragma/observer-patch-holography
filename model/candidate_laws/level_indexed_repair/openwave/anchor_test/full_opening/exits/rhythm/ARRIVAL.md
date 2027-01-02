# Who first sees the change?

**2a and 2b · OW-03/30.** At its 73rd new receipt, worker 37 receives one extra grant. Opening 1744 gives three different answers to the same question. At which entry will a detector first see a different sign compared with the matched run without that grant?

| Cleared before launch | At 32 | At 33 | Work saved by the extra grant |
|---|---:|---:|---:|
| Nothing | 150 | None | 1 |
| A, one grant at 34 | 158 | None | 1 |
| B, one grant at 37 | None | 158 | 0 |

“None” covers the first 288 postings, counted from one. Each worker can make the comparison by keeping just the signs of its own issues and receipts and matching the launch. To price work separately, clear the remaining stock and ask how many bids are needed before the [probe from 26](../TWO.md). An equal shift of the [late phase](README.md) can have two different first dates. A repeat grant at 37 is detectable too, but in a different book.

[Prediction on main before acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/2b9b9d82159a9548cbc1efa9c3d6d3583e577648/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/rhythm/ARRIVAL_PLAN.md) · [All signed records](arrivals.json.gz) · [Acquire](arrival_capture.py) · [Read and check](arrival.py)

## What one worker can tell without the comparison copy

[Replay the local detector](local_date.py) with `python3 -IBS local_date.py`. Compare each sign with the one twelve entries before it. After fourteen consecutive matches, announce the first disagreement. This retrospective rule needs neither a matched copy nor a launch index to ring. It needs at least 26 postings before the break and a window inside the first 288. On both priorities together it dates all 60 detectable changes and stays silent in the other 96 detector books, including both books on the six reference runs. Thirteen matches would give a false alarm on the blank at 33 on entry 26.

A separate lookup of the last sixteen signs suffices here. Fifteen cannot always work. At 32, the last fifteen signs ending at 150 on blank then B at threshold 73 match those ending at 30 after A alone.

**What caused the break?** On B then B at threshold 74, entries 20–192 at 33 duplicate entries 980–1152 on B alone, including every payer and outgoing door. One sees the same break at 170 or 1130. Outside the window an ordinary end of funding can reproduce the local evidence of a late intervention.

## The full comparison

Use the [same protocol](README.md) with 576 grants to each source. Load 1 at launch and 0 upon reaching its second receipt. The offset table in the [plan](ARRIVAL_PLAN.md) comes from projecting the service on shorter donor counts. Freeze it before testing any of the following dates. Add one grant at 34 or 37 on the intake reaching 73 through 78. Use the actual intake end $q$ on that donor's clock. The forecast at the chosen receiver is $2q+d$ on its posting count, with $d$ fixed by the start, donor and $q$ modulo six. No fit uses the later flight.

| Start then addition | Receiver | First differing entry for thresholds 73 through 78 |
|---|---|---|
| Blank then A | 32 | 162, 162, 162, 162, 174, 174 |
| Blank then B | 32 | 150, 162, 162, 162, 162, 162 |
| A then B | 32 | 158, 170, 170, 170, 170, 170 |
| B then A | 32 | 158, 158, 158, 158, 170, 170 |
| A then A | Neither | No change through 288 |
| B then B | 33 | 158, 170, 170, 170, 170, 170 |

Both receipt priorities give the table. The other detector stays unchanged through 288. **72 of 72** comparisons match, including 18 intakes that pass their target. Each set of comparisons shares its reference, six reference runs in all. Reversing traversal reproduces the records. For every run, the four periods at 32 starting at 241 give the correct price and the later signed probe agrees at every worker with the corresponding cleared preparation.

The slope two comes from comparing six donor receipts with twelve detector postings in a repeating regime. The intercept can change even for the same donor and recipient at the same donor count. At $q=73$ the blank gives $d=4$ for B, the A start gives $d=12$. A price-independent offset for that pair fails. These are first detectable differences after local handling. A speed, a distance and a common proper-time scale cannot be read off the offset.

Run `python3 -IBS arrival.py` here. With the native dependencies run `python3 -IB arrival_capture.py` to repeat the settlement and interventions.
