# What reaches W on receipt 88?

**2a and 2b · Whole Level 0 opening 5007 · bid 3.** Compare Ada's latest delivered mark at worker 35 (W) on two successive receipts. **If the mark stays fixed from R87 to R88, R89 has company. If it advances by three, R89 arrives alone.** This retrospective rule agrees with all 306 completed trials on the [late funding program](README.md).

## What W can record

The [law](../../../../../SPEC.md) names Ada (0) and Bea (11) as clock readers in this opening. Every working payment carries the two latest known marks. On each receipt the worker keeps the greater mark for each reader. A reader then advances its own mark. See [the receipt operation](../../../../../service.c) and [the local journal](../../../../../engine.py).

W receives these marks. In this registration the compact archive retains W's contact slots and labels, while only 0 and 11 journal the peer mark at every receipt. The table **infers** the marks at W from matched records. The [separate experiment registering W as a reader](FRONT.md) tests the Ada reading directly. That change of registration replaces 11's role. The single comparison of Ada's marks works without reading 11's clock or dating any two stations simultaneously.

## Preparation and results

Clear the opening, then clear a unit at 25 and one at 3 in turn. Give 96 each at 0 and 1 together. Count receipts (R), issues and directed payment ordinals from this release, separately on each book. Give W three at the selected contact and, after their respective 300th issues, give donors 0 and 1 their scheduled additions. No other grant follows. Use both intake priorities. The [main records](books.json.gz) and [additional records](cross.json.gz) cover the 294 and 12 programs specified in the [acquisitions](acquire.py) and [crossed controls](cross.py).

Marks in the table are credits on the readers' own clocks. At release Ada has 104 and Bea 100, from 101 and 99 at initial clearance plus 3 and 1 during preparation. W's R87, following issue and R88 are W's entries 176, 177 and 178. The first two give the same pair. Company means that at least one other receipt shares R89's uninterrupted group before the next issue.

| Extra at 0 | (Ada, Bea) at R87 | (Ada, Bea) at R88 | Ada advance | R89 | Trials |
|---|---|---|---:|---|---:|
| 0 | (319, 316) | (319, 319) | 0 | grouped | 118 |
| 1, 6 or 12 | (319, 316) | (322, 320) | 3 | alone | 188 |

The additional funding at 1 varies as specified in each trial. Neither donor's choice enters the comparison. Equality of the two marks at R88 also separates these trials, but that comparison depends on the two clock origins.

## Why both marks arrive

1. Start with W's prefix through the chosen receipt. For each included receipt from a payer, include that payer's book through the issue with the same ordinal on that directed link. Repeat until no prefix grows. All earlier payments have cleared at release, so the two sides can start counting anew. The [reader](paid.py) hides W's entries after 178 and uses no service cuts.
2. The largest credit reached on each reader's included prefix is the corresponding mark at W. Each included reader receipt propagates its credit along the matched path by the maximum rule. Conversely, tracing any received mark back through a copy or local retention reaches a reader receipt in these prefixes or a mark already present at release. Here both prefixes include new reader receipts. All earlier marks are bounded by the respective release credits. This proves both bounds without assuming a speed or shared clock.
3. At R88 one path attains both maxima. Count backwards from W's last receipt. At each relay take the latest receipt from the next named payer before the matched issue. In every trial the named issues below are the **last entries** of their respective included prefixes.

| Payer → receiver | Ordinal if R88 carries Ada 319 | Ordinal if R88 carries Ada 322 |
|---|---:|---:|
| 0 → 11 | 104 | 105 |
| 11 → 14 | 73 | 73 |
| 14 → 13 | 58 | 58 |
| 13 → 22 | 59 | 59 |
| 22 → W | 44 | 44 |

Thus the last payment alone carries both displayed marks. The path is shortest in payment count. Expanding backwards from W one directed link at a time in the [measured door table](../../read.py) first reaches 11 after four links and 0 after five. There can be other paths. The [earlier report at 11](PREDICT.md) counts the intake before issue 73 on its link. This calculation identifies which clock information that issue conveys.

## How early can the comparison work?

For each of the 25 shared starts and both priorities compare no extra funding with additions (1, 0), (1, 1) and (6, 6). In all 150 comparisons, the preparation and every matched signed prefix agree through W entry 177. The label, pair-page and mark updates use those same receipts and the common opening, so those data cannot distinguish the alternatives through that issue. Even W's own compact entries agree through 178. The delivered marks first distinguish the paired alternatives **at R88**, one receipt before the answer.

This bound concerns signed payments and the information those payments carry. Donors can read their own grants earlier. The forecast assumes the stated intervention at W and allowed later inputs. Changing the [dose](PREDICT.md#does-the-probe-itself-matter) or allowing additional payments outside the program requires a separate test. Agreement on this set gives no general continuation rule for a freely controlled apparatus.

Run **python3 -IBS paid.py** here to verify the marks, paths, matched controls and R89 scores.
