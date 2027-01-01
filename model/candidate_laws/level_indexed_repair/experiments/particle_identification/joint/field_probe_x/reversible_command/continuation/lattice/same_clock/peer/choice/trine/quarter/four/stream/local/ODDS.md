# One starting bit changes the third prediction

**2a · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=start-parity) · [Reader](adaptive.py) · [Adaptive protocol](../../../../../../../../../../../../../../../openRSI/community/spacing/adaptive/README.md)**

On the long stream funded with 1,760,000 extra units at 7, 0 learns the [offset](FORECAST.md) before the experiment starts. Keep the existing adaptive waits unchanged. At each selected mark ask for the sign Z, the product of four U answers on positive L. Count all 524,288 starts from receipt 513 on each book, including actual successors. These are overlapping comparisons.

With only the selected signs retained, eight successive trials have exactly the distribution of independent signs with a positive chance of 1/4. Now let 0 retain **one more bit**. Was the starting receipt number even or odd? Swap the names of the two classes when the offset is odd. This is the parity of the starting counter. The first two signs still obey the same law in each half.

| Earlier signs | Third positive, even | Third positive, odd | Pooled |
|---|---:|---:|---:|
| + − | 24,576 / 49,152 | 0 / 49,152 | 1/4 |
| + + | 0 / 16,384 | 8,192 / 16,384 | 1/4 |

The complete local record predicts all nine signs given the apparatus and the starting receipt. The reader checks every predicted counter against an independent pooled reconstruction, on Level 2 and bounded 202 with both priorities. Even the first eight signs and starting parity together can miss the ninth. On bounded 202 starts 555 and 537 give seven negatives then a positive. The ninth is negative at receipt 71,629 and positive at 71,611 respectively.

**A control with different waits.** With the starting bit and a round number, use fixed offsets (0, 1, 112, 57,345) for even and (0, 1, 113, 57,344) for odd. All four signs are independent even within each half. The two low-bit questions have positive intervals of length 64 displaced by 48 modulo 256. The high pair has length 32,768 displaced by 24,576 modulo 131,072. Each overlap occupies 1/16. All high intervals and overlaps contain equal counts of each low residue. The pairs therefore factor. This uses different schedules for the two classes and a round number, outside the [single schedule](../forecast/SPACING.md) and [autonomous bit](../../../../../../../../../../../../../../../openRSI/community/spacing/adaptive/memory/ONEBIT.md) bounds.

## What a paid shift changes

On the shorter [three-offer books](FORECAST.md), compare marks 513 through 640 with marks 23,086 later. The [audit](audit.py) checks all grants enter the later causal prefixes and none enter the earlier ones. The counter shifts by 262,144 for A, 131,072 for B and 233,351 for C, including the elapsed marks.

The laboratory [converts](../detector.py) even counters to bits 1 through 9 and odd ones to bits 10 through 18, numbering from zero. It uses the [four-group responses](../../README.md) checked on 192 paid releases. Write $w$ for this nine-bit word. On positive L the four U answers use only its low seven bits. Z is positive when $32\le w\bmod128<64$. The M question uses U,U,V,V on a fresh copy. A can only change an unused bit. B toggles bit 7 on odd counters, changing M exactly when $w\bmod128<96$ on those counters.

* Both A and B restore all four U signs on every pair. M changes on **0 of 128** pairs with A and **48 of 128** with B in each of the five tests. On the held-out opening the first change is on the pair starting at 513. C changes the U tuple on 119 pairs there.
* This is a **paired** comparison. Translation preserves every single-setting marginal on a complete uniform cycle. The 128 pairs are a smaller sample.
* For preserving Z on **every** start with a possible M change, the relative shift must be a quarter cycle in either direction. Odd shifts exchange low and high tests whose positive overlap is only 1/16. Even shifts must preserve the high interval, hence be multiples of 131,072. Half a cycle leaves M unchanged. The [enumeration](check.py) finds zero, zero and nine unordered pairs of equal-size offers of one, two and three units respectively with the required relative shift among the 21 workers, after all grants enter.

The conversion, detector copies and uniform counting are supplied. Source and detector are separate experiments. The [direct two-question test](README.md) uses neither conversion nor copies of a second instrument. Neither result proves quantum coherence.

Run `python3 -IB adaptive.py` for the long books and `python3 -IB check.py` for the short comparisons.
