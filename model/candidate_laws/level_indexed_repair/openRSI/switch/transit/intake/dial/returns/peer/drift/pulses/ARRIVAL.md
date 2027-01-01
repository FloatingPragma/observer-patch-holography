# What 131 can tell on arrival

**2a and 2b · Level 202, q97, seed 1477.** On the 3,275 settings of [the one-payer calendar](PAYER.md), observer 131 can compute its 49,864 proposed pulse dates by comparing **three fixed registrations**. No two fixed registrations allowed by the standard monitoring routine suffice. This is a finite lookup on a known menu. The registration choices are compared on matched copies. Elapsed time still needs an independent measurement.

[Replay](arrival.py) · [Reconstructed marks](arrival.json.gz) · [Native registrations](arrival_marks.json.gz) · [Native replay](arrival_native.py)

[Two proposals at 131](SPLIT.md) differ even when all mutual reports through the comparison agree.

## Comparing two intervals

Use opening B after 18's receipt 57. Move one unit from 46 to 14, then add one at each of the four listed buyers. For this comparison use $P=46$ and $C=20$ on the original menu. Tell 131 the two possible preparations without identifying the one used. Count pulses from 170. At 131 they arrive at lifetime credits 28 and 32. The signed word agrees through entry 22, the third pulse at credit 35.

| Extra buyers | Mark from 100 at 131 credit 30 | Signed lengths reached at 135 at the two pulses | Predicted interval at 131 |
|---|---:|---:|---:|
| 0, 29, 31 and 46 | 54 | 10, 16 | 166 |
| 0, 29, 46 and 50 | 55 | 10, 17 | 186 |

The mark is available **two receipts before** the second pulse. The archived native registration supplies it. Credits 24 through 29 carry the same marks from 100. With fixed rates and the same timing convention across the two purchases, a separate timer at 131 should give the second duration divided by the first equal to $93/83$. Counting local receipts alone gives 1. The prediction cancels the choice of origin on each purchase. Two pulses per purchase suffice and one supplies no interval.

One more pulse gives a test that needs no transfer of rates between purchases. The count at 135 at the third pulse is 22 in both cases. With local price $P>0$ per pulse and outside price $C>0$ per signed entry, the intervals on the first purchase are both $P+6C$. On the second they are $P+7C$ and $P+5C$. The second interval divided by the first is therefore **1 versus strictly below 1**, even with different positive prices on the two purchases. At $P=46,C=20$ the second ratio is $73/93$. Both books give $3/4$ on the raw 131 credit count. These tests apply to the pulse dates, independently of how the intervening issues are dated.

## The registration limit

Let $N$ count the signed entries reached at 135 on pulse $A_i$, including issues. As before the proposed date is $117+46(i-1)+20N$. The record used on arrival is 131's signed word through the receipt plus the successive credit marks from a fixed set of stations. A mark means the latest credit reached at that station. The comparison uses no buyer labels, later entries or timing outside the books.

The [monitor](../../../../radar/dispatch_acquire.py) registers one even and one odd station. Each extra channel for 131 therefore uses a separate deterministic replay with an even partner, checking that the signed books agree. This is a comparison between registrations of the same setting. It does not place three physical mark channels in one run.

For each row below, the two preparations have identical signed histories at 131 through the stated pulse and identical earlier values of $N$. Follow every matched issue backwards, including the histories before the cut, to compare *all* delivered mark histories through that pulse. The last column gives exactly the even partners whose histories can distinguish the pair.

| Compared settings | Pulse | $N$ in each case | Distinguishing even partners |
|---|---:|---:|---|
| B, the two four-buyer settings above | 2 | 16, 17 | 100 |
| B/move-71-12 and B/cross-71-14 | 8 | 59, 58 | 12, 42, 44, 46, 94, 96, 98, 164, 166, 168, 260 |
| A/move-71-12 and A/cross-71-29 | 7 | 52, 53 | 0, 8, 14, 16, 18, 20, 36, 48, 52, 54, 56, 102, 104, 106, 108, 110, 112, 114, 174, 176, 178, 180, 184, 186 |

Here move and cross name the [earlier dispatch controls](../../../../radar/DISPATCH.md). Start with the extra units at 14, 29, 31 and 50, then move one unit from the first named site to the second. The three sets are disjoint, so a fixed choice needs at least three partners. This proof allows unlimited memory and arbitrary decoding. It concerns fixed partners, with the same selection for all settings.

## A sufficient lookup

At each post-cut receipt, subtract 39 from the mark of 100, 153 from the mark of 12 and 25 from the mark of 106, replacing negative answers by zero. These are fixed thresholds. Observer 12 starts at credit 152 on A and C and 153 on B. The threshold uses the larger value on all three.

Group the 49,864 pulses by 131's signed entries from the cut through that pulse and the nine most recent triples of adjusted marks, taking every available triple if fewer than nine. Every group has one value of $N$. With only eight triples, B with two extra per buyer and B/long2-14 at $A_{16}$ agree but give 113 and 112 respectively. This minimum concerns the window for those three adjusted histories with the full signed prefix retained. It does not optimize over all reader triples or all encodings.

Only nine individual marks need be retained. Count lag zero at the current receipt. Take 100 at lags 0, 1, 3, take 12 at 0, 8 and take 106 at 0, 1, 3, 7. Record a missing value for a stop before the cut. On this panel these nine suffice and no eight positions among these 27 do. The [eleven witness pairs](arrival.py) agree on the signed word and differ in $N$. For each pair list all differing positions. A valid selection must hit every list. Five lists have disjoint positions. The next three require at least two choices because their intersection is empty. The final three also require two. These seven groups of positions are disjoint, giving $5+2+2=9$.

## What a same-lane mark would change

If 131 could also read the reached receipt count at 135, the minimum would fall to two. In the first four-buyer comparison, only 77, 100 and 135 distinguish the pair even if both lanes are admitted. On A/move-12-44 versus A/move-5-44 the signed word through pulse 11 and all three mark histories agree. The lengths at 135 are 77 and 78. This excludes every fixed single partner.

For sufficiency retain the current mark of 135 modulo four. There are 17 ambiguous groups. Split them by the parities of the marks from 174 at 131's own credits 61, 62 and 68, using only readings already made. No ambiguity remains. Removing any of these three bits loses a distinction. Another choice uses the entire mark history from 135. Seven ambiguous groups remain, all at pulse 11. Even adding the full history of marks from 170 leaves them. One bit resolves these groups. Was the mark from 264 at 131 credit 61 equal to 16 or 19? Yes gives 78, no gives 77. Both controls reconstruct the count at 135 from the books. The opposite-lane restriction prevents reading it directly at 131 with this monitor.

## Where the lookup runs out

On the [twelve concentrated purchases](DELIVERED.md) there are 384 A pulses. The nine individual positions identify 209 familiar signatures, all correct. The remaining 175 are unseen. Extending the table to the 384 gives no conflict. The two same-lane controls recognize 254 and 242 respectively with no misses among recognized readings.

On twelve B purchases with seven extra per buyer, one extra at one of the twelve and two at 135, all 385 A pulses are unseen by each lookup. The nine-position selection now has one ambiguity. At pulse 16 on further7-12 and further7-44, 131 reaches credit 79. The signed words match, and 26 of the last 27 adjusted mark positions match. Only station 100 at lag two differs. Its native mark at credit 77 is 117 or 118, and the reached lengths at 135 are 110 and 112. Add that mark. It distinguishes the two and suffices on all three panels together. It lies outside the eleven earlier lists, so the new minimum among the 27 is **ten**. This is an adjustment after seeing the comparison.

Run `python3 -IBS arrival.py` for the indexed replay and `python3 -IBS arrival_native.py` for the direct registrations. Add `--rebuild` to the first command to reconstruct the projections from signed histories. Use `python3 -IB arrival_native.py --acquire` with the build dependencies to repeat the registrations under both service traversals. Eight initial purchases have five registrations each and four further purchases have three each. The remaining readings are reconstructed.

The lookup predicts a proposed date on the identified domain. Its validity as a clock still needs a duration measurement independent of this calendar.
