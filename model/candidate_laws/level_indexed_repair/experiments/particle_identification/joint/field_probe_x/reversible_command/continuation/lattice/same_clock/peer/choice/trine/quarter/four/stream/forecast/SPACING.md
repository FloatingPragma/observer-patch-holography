# Three fresh readings, then a certain answer

**2a and 2b · Observer 0 counts receipts from 7.** On the original [stream detector](README.md#a-short-test-of-the-calibration), take four readings on positive L at offsets **0, 1, 608 and 609**. In each reading the four observers ask U and multiply their first signs. Call this product Z. A positive has frequency one quarter. Every pair and every triple has exactly the distribution of independent trials. After three positives the fourth is **always negative**. Fresh trials would give 2,048 four-positive starts per book. We find zero.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=four-marks) · OW-03 clock control · [Exact check](spacing.py) · [Source books](../books.json.gz) · [Detector books](../../books.json.gz)

## What earlier readings tell the observers

Count all 524,288 starts from receipt 513. Use actual later receipts, even at the end. Both receiving priorities on Level 2 and bounded Level 202 give the following counts per book. The Community team's proposed offsets 0, 303, 608 and 911 give the very same table.

| Positives among the first three | Starts per order | Fourth positive per order | Conditional frequency |
|---:|---:|---:|---:|
| 0 | 221,184 | 57,344 | 7/27 |
| 1 | 73,728 | 16,384 | 2/9 |
| 2 | 24,576 | 8,192 | 1/3 |
| 3 | 8,192 | 0 | 0 |

The first three answers allow a forecast before taking the fourth. No trial is dropped. The same forecast holds for **every fixed spacing that passes the six pair checks**, including unequal gaps. The shortest span passing all six is 609 receipts. At a gap of 606 the pair already gives 22,356 double positives instead of 32,768.

## Why the fourth forecast holds for every spacing that passes the pairs

The [Community proof](../../../../../../../../../../../../../../../openRSI/community/spacing/README.md) and the independent [gap count](spacing.py) give the following pair test. The counter $s$ advances by $h=10448955$ per receipt. When $s$ is even the detector tests a quarter of the 256 residues. When odd it tests a quarter of 131,072. Call these the short and long intervals. Opposite-parity offsets pass automatically. Among starts of the appropriate parity a translated long interval takes exactly a quarter of every short residue.

For equal-parity offsets at gap $g$, the phase displacement $hg$ must be ±32 modulo 256 and the two long intervals must be disjoint. These conditions suffice. Exactly 512 even receipt gaps modulo 131,072 pass, starting at 608.

Three offsets of one parity cannot pass all pairs. Two displacements of ±32 from the first would differ by 0 or ±64. Four offsets therefore need two of each parity. Each pair of equal parity spans at least 608 receipts, so distinct endpoints require a span of at least 609. Our shorter example attains it.

* On every start one of the two pairs uses disjoint long intervals. Four positives are impossible.
* In any triple, the same-parity pair can both be positive only on the half of starts using short intervals. There their overlap fraction is $1/8$. The remaining long interval takes exactly a quarter of that overlap. The triple frequency is $1/64$. All other triple outcomes follow by subtraction using the pair and single frequencies.

The proper marginals fix all sixteen counts once the four-positive count is known. For a specified order with $k$ positives, inclusion and exclusion give probability $(3^{4-k}-(-1)^k)/256$. This yields the forecast above.

## A check with imperfect readers

The observers can keep just whether the four signs include an even number of positives. This uses every start. On both schedules they count **262,144 even** per book. Independent trials at the measured one-quarter frequency predict **278,528**.

This comparison survives unknown independent sign errors. Write $X_i=+1$ for a negative reading and $-1$ for a positive. The even count gives $E[X_1X_2X_3X_4]=0$. If a detector reverses each reported product with a fixed probability $q_i$, independently across readings and independently of the true answers, its mean sign becomes $(1-2q_i)/2$. The four-sign mean remains zero because the independent error factors multiply zero. For fresh readings the four-sign mean is the product of the four measured means. The predictions therefore differ whenever all four measured means are nonzero under this error model. No estimate of the individual error rates is needed.

For example, **supplying** an error probability of 1/8 on each reading gives a positive frequency of 5/16. Per 524,288 starts the expected even counts are 262,144 and 267,328. This is an exact calculation of expected counts. It is no measurement of detector noise. Correlated errors or faults that depend on the true sign can invalidate this calibration. The overlapping starts give no independent sample size for a significance test.

## Scope

The one deposit at 7 drives the clock. The laboratory supplies the [word conversion](../detector.py), positive L preparation, separately measured detector responses and equal weighting of starts. The spacing theorem concerns this conversion over a full counter period. It applies to a finite book wherever all the required continuations exist. We replayed both schedules on all four books. The result excludes recovering fresh trials by fixed timing alone here. The [feedback experiment](../../../../../../../../../../../../../../../openRSI/community/spacing/adaptive/README.md) lets earlier signs choose the next gap and achieves eight independent signs for this question. A particle frequency and its energy are still open.

Run `python3 -IBS spacing.py` in this directory.
