# Does one average rate work across a change of supply?

**2a and 2b · OW-03 and OW-26/27.** On one continuous book observer 32 receives six blocks with one pair of report increments, then six with a different pair. All twelve have identical totals on every signed contact. Applying a square-root clock to the combined totals gives a duration **114 to 115 parts per million longer** than adding its readings on the pieces. This is a test of the proposed clock. No physical duration was measured.

[Signed records and mark digests](join.json.gz) · [Native acquisition](join_acquire.py) · [Replay](join.py) · [Stationary hypotheses](PREDICTIONS.md) · [A matched cut at all three stations](MIXTURE.md)

## Two orders, same funding

Start on a fresh settled blank of [1744](README.md), stock four, placement one. Grant 14,400 each to 0, 2, 4 and 10 at launch. At 3, 5 and 11 use the same local receipt trigger as before. Give the high supply of 3/16 on the first 2,400 receipts from 0 and zero on the next 2,400, or reverse the order. In the high stretch add $\lfloor 3j/16\rfloor-\lfloor 3(j-1)/16\rfloor$ units after intake j from 0, numbered within that stretch. Each recipient gets 450 extra units in either order. This switch is a laboratory intervention.

Number the payments from 1 to 2 from launch, starting at one. Follow each marked payment out along the [two routes](README.md#match-the-signals). Use the first subsequent issue toward the next worker. A block at any worker begins with its marker and excludes the next marker.

Immediately before each marker keep both latest reports, in credits since launch, and their **ages**. An age is the number of subsequent local postings since the held value last increased. It is zero if the immediately preceding posting increased the value. This counts the observer's own entries and requires no synchronized date.

Take six consecutive blocks starting from payment 100, then six starting from 2,500. Space the launches by 336 in a high stretch and 357 in a zero stretch. At every outward relay and both receivers the signed word, the two advances at each posting relative to the preceding cut and the two ages at corresponding cuts repeat for all six copies. At 32 the advances over one block are (897,834) on high and (849,849) on zero. This gives separate equal repeats on each side. The next comparison includes the change itself.

## Twelve contiguous intervals on one book

With high first, take launches 390 through 2,406 spaced by 336, then 2,406 through 4,548 spaced by 357. The common boundary was selected in a payout replay before native acquisition. It is six launch ordinals above 2,400. The intervention runs on other workers' receipts. A relay at this boundary is not a timestamp of the intervention.

At 32 the thirteen markers are postings $875+756i$ for $i=0,\ldots,12$ in both priorities. Immediately before the shared posting 5,411 the held values are (6,419, 5,969). Both ages are one at every cut. Each interval contains 126 issues on each door and 189 receipts on each incoming contact.

| Intervals | Report advances | H | K | P |
|---|---|---:|---:|---:|
| First six, each | 897, 834 | 336 | 63 | 63 |
| Last six, each | 849, 849 | 357 | 0 | 63 |

H, K and P here are the [linear readings from the advances](README.md#match-the-signals). They add on concatenation. During a transition the interpretation of K as newly supplied units inside the same physical exposure would require further evidence.

**The order resolves a residual difference.** The signed words agree within each group of six and differ across the change. The seventh block has the same report totals as the eighth. Yet their first four postings give cumulative advances from the preceding cut of (0,1), (0,1), (4,4), (4,4) versus (0,2), (0,2), (4,2), (4,2). From posting five onward the advances agree. Equal totals and equal ages at both ends cannot certify identical exposure.

Reverse the supply order. Keep the boundary at 2,406, now with 357 before and 336 after. The adjoining blocks still have the same five signed totals. The second returns **(897,833)**, one credit short on the second report. At boundary 2,400 instead it has only 752 postings and returns (893,830). A stationary formula cannot simply be assumed through the switch.

## A conditional test of pooling

Suppose one fixed gain converts $\sqrt{HP}$ to a duration at 32, on each piece and on their union. This extends the [power example](PREDICTIONS.md) beyond its stationary hypotheses. In particular no setting-dependent multiplier is allowed here. The ratio of the pooled prediction to the sum is

$$
\frac{\sqrt{(336+357)(63+63)}}{\sqrt{336\cdot63}+\sqrt{357\cdot63}}
=\frac{\sqrt{66}}{4+\sqrt{17}}>1.
$$

The factor of six cancels. The inequality follows also by strict Cauchy–Schwarz since P/H differs. A duration additive on this record cannot use that same formula for both. A rule that evaluates rates separately and integrates them can escape. This comparison assumes no stationary geometry during the change.

## Count returns without knowing the initial phase

Use the **separate six-copy windows** at 100 and 2,500. Apply the [reference calibration at 1 and drive adjustment at 32](PREDICTIONS.md#one-local-quantum-test-and-one-bearing) to these preparations only if the same stationary hypotheses hold on the separate stretches. Zero supply sets 16 turns per block, 96 in six. Run the adjusted high-supply drive continuously across all six high blocks. Require a stable independent cycle counter with monotone phase and one registered return per turn, including no skipped or added counts at internal cuts. A single final quantum fringe cannot count the turns.

For any starting phase a half-open interval of x turns has either $\lfloor x\rfloor$ or $\lceil x\rceil$ returns. On two high blocks the square-root prediction gives $8\sqrt{17}$ turns and hence 32 or 33 returns, against exactly 34 from whole contact totals. On six it gives $24\sqrt{17}$ turns, between 98.954 and 98.955, against 102. Even with **a quarter turn of total error** in either prediction across all six, the first gives at most 100 returns and the second at least 101. The counter and calibration are supplied tests. No phase or return count is inferred from the signed books.

Run **python3 -IBS join.py**. The reader checks all 38 signed books, each mark digest and both orders in both priorities. The marks use the [same clipping and half-service sampling](marks.py) as before. Within an intake the posting-by-posting values follow from the recorded order. With the model environment run **python3 -IB join_acquire.py** to repeat both traversals.
