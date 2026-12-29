# Correcting a clock from its exceptional turns

**Janus Scatter · Agreement · 1, 2a and 2b.** A home can repair the [six-count mistake](SECOND.md) with a two-bit sum. For two vacancies on the released 80-home chart the corrected clock always includes the true separation if both tag windows are readable. The clock uses intermediate messages. It measures ordered comparisons, with no independent calibration of elapsed proper time. The final law remains open.

[Plan](CORRECTION_PLAN.md) · [Calculation](finite.py) · [Reader](correction.py) · [Counts](correction.json)

## 1 · Why the two tag readings can be trusted here

Follow the address a tag would occupy under the fixed rotation at each transfer. Along each such path, the set of occupied receipts is an interval, possibly empty. We make this claim only for the twelve receipts and two vacancies.

Here is a finite proof. Start at each of the 28,680 unordered pairs of distinct slots. At different homes the next pair is forced. At a shared home allow both rotations at every visit, even inconsistent choices for a repeated tag. There are 31,920 paths. Label every position by the opening slot that reaches it under fixed rotation. After each receipt mark all labels ever occupied, and mark as ended any such label that is now vacant. In the [enumeration](finite.py) no ended label is ever occupied again.

A direct explanation uses the circuits. To interrupt a tag on a fixed path requires a deflecting meeting. If the sole occupied slot is $q$ modulo three, a deflection sends its tag onto the fixed path of $q-1$. The vacant paths are now those of $q$ and $q+1$. The two incident circuits share just one edge and run along it in opposite directions. The next meeting can be at the starting vertex after the least common multiple of the lengths, or at the other end of the edge after a number congruent to $+1$ on one and $-1$ on the other. The lengths here are 6 and 6 or 5 and 6. With at most ten more transfers that can alter a recorded receipt, only the return after six is possible. There the survivor is in $q-1$. Its deflection would fill the path of $q+1$, leaving $q$ vacant. A third meeting is beyond coverage.

Whenever two successive positions of a fixed path are occupied, their tags are opposite. Even at a deflection, a positive surviving tag moves onto a previously vacant path, so no occupied-to-occupied pair violates the sign rule. The interval property now relates **any** two occupied observations along a path. Align the three overlapping positions in each [reference window](README.md). Every position represented in both readable stamps must agree after the signed shift for the actual separation. This argument does not require the entire ring to stay occupied outside the observed positions.

Three vacancies can break the proof at the earliest possible receipt. Leave slots 1, 2 and 49 empty with a positive tag at 0 and a negative one at 33. At the first meeting the tag leaves its fixed path. At the next, slot 24 is vacant, slot 25 receives the reversed tag from 33, and slot 26 is vacant. The second deflection puts a negative tag back on the path from 0. Its first three observations are $+,0,-$. Six of the 32 fresh controls had the required signs and all six displayed this pattern. None of the other 26 did.

## 2a · What the reader adds

Let $a,b,c$ be three successive turns from the reference neighbour. The pair $(a,b)$ would normally advance by $Q(a,b)=(b,-a)$. If $c=a$, record a slip of $-1$ when $a=b$ and $+1$ otherwise. In the first case the pair stays still. In the second it advances by two quarter steps. All other triples contribute zero. Therefore the measured final pair equals $Q^{d+S}$ of the initial pair, where $d$ counts the comparisons between marks and $S$ sums the slips. Keep $S$ modulo four and rotate the endpoint back by $S$.

At home 11 in the original failure, two losses give $S=-2$. The corrected turn admits 2, 6 and 10. Only 6 fits the tag readings. A run with a slip at every step would use information from every step. This argument is exact bookkeeping on received turns and does not provide an independent physical rate.

Test 240 fresh releases at all 80 homes and all 15 pairs of nonoverlapping windows in the [plan](CORRECTION_PLAN.md). Ignore whether any vacancy arrived at the marks. All readers try counts 0 through 11. The period calculation predicted the complete corrected set in every readable case.

| Reader | Correct unique | Includes truth and ties | No match | Broken window | Wrong nonempty set |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tag circuits | 121,368 | 140,143 | 0 | 26,489 | 0 |
| Plus original turns | 256,783 | 981 | 3,747 | 26,489 | 0 |
| Plus corrected turns | 260,520 | 991 | 0 | 26,489 | 0 |

These are overlapping comparisons within a release. They test a finite implication. They are not independent statistical trials.

## 2b · A separate reading of both vacancies

Restore consistency of opening tags, leaving 31,320 legal paths. Group them by the sets of homes departing from quiet turns, truncating after publication $t+1$. For each $t$ from 2 through 10 every group has exactly one unordered vacancy pair at receipt $t$. All 2,160 pairs read from turns in the new releases matched the withheld signs. This recovers two addresses retrospectively. It neither labels an individual vacancy through a collision nor predicts a trajectory before its distinguishing turns.

Even all eleven publications leave 240 signatures ambiguous on receipt 1, 60 on receipt 11 and 300 on receipt 12. The two-slot preparation, the contact chart and alignment of reports are supplied. This is a result on pooled records, with no inferred 3+1D position.

## Replay

Set up the [Collider kernel](../../README.md#replay) and run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.returns.correction "$KERNEL"
~~~

The [output](correction.json) gives separate canonical book digests for the two preparations, both checked against independent Python settlement. Clock rows give count, uncorrected verdict, tag verdict, corrected verdict and frequency. Triple rows give the two opening tags, three successive readings and frequency. Catalogue widths give histories per full signature and frequency. Prefix counts run from three to eleven publications. Ambiguity counts run from receipt 1 to 12.
