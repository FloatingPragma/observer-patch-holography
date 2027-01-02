# Two relay reports predict a comparison at 4720

**2a and 2b · OW-26 and OW-27.** Observer 4720 compares P from credit 332 to 333 and Q from 333 to 335. On the [joint preparation](NESTED_GAPS.md) ask two other workers for one bit each.

* **3502** reports whether it reached credit 657.
* **4937** reports whether 5162 paid it on credit 284 or 285, or both.

If either says yes, predict **30Q below 41P**. If both say no, predict **30Q above 41P**. These two reports suffice on every one of the 43 qualifying releases under the [common shape hypothesis](RELATIVE_GAIN.md). Even the entire delivered history of one extra worker cannot suffice. The classifier reads no timing data, release identity, remote path or distance weights. The proof of its timing prediction uses a specified family of clocks.

[Local intervention](PAID_RETURN.md) · [Native measurement](acquire_relay_pair.py) · [Signed records and arriving packets](relay_pair.json.gz) · [Exact reader](relay_pair.py) · [All 520 paths](common_rates.json.gz)

## The observations

Use bounded Level 202, opening 1477, placement zero, stock one. Clear 8,192 each at 732 and 2124 together. On a fresh copy each time, grant one at a worker other than A = 5170 and B = 4720. Use the [520 releases](common_rates.json.gz) with at least two new receipts at both to constrain the clock family. For the test, B needs only to check that it has reached credit 335. Out of all 6,424 eligible single grants, exactly 43 give B at least six new receipts. All 43 are in the panel of 520 and together have 11,871 transfers. We selected the two relays after reading these paths. The native replay checks both priorities and both traversals.

At the initial clearance the four credit totals at A, B, 3502 and 4937 are 215, 329, 656 and 283. Neither relay is a launcher on these releases. At 4937 both requested credits arrive in every case. Where one or both bits are positive, **at least one qualifying payment occurs strictly before B reaches 333**, the start of Q. The chain carrying the single live grant proves this ordering. At 3502 a negative answer requires establishing that no new credit arrived. Compare complete books after clearance. These findings do not establish that B could learn the bits or act on them by 333.

| At 3502 | At 4937 | All 43 | Matching both receivers' inputs on 3142 |
|---|---|---:|---:|
| No | No | 27 | 11 |
| No | Yes | 4 | 1 |
| Yes | No | 9 | 4 |
| Yes | Yes | 3 | 3 |

On 3142, worker 3502 receives once from 3321 at position 176, before B's credit 333 at position 210. On 5873 it receives nothing. At 4937 the first two arrivals are from 4716 on both releases.

## Why one extra worker cannot do it

Keep both receivers' full histories. Give a candidate worker its own grant status, every signed posting and every incoming packet, including the sender's mask, both reporter marks and all ten page values before any discard. The preparation through the first clearance agrees for each fixed priority. The archive records all later changes at every visited worker. A worker with no new activity retains that same input. Even taking both priorities together yields the following result.

* Releases **3142 and 3323** give opposite predictions. Exactly 42 workers distinguish the releases. None is within five contacts of B.
* Releases **6114 and 5873** also give opposite predictions. Exactly 31 workers distinguish these releases.
* The two sets are **disjoint**. All four releases belong to the 19 matching both receivers through all their deliveries. A fixed extra worker sees identical inputs on at least one of the two pairs.

This proves the minimum of two extra workers even on those 19. Allowing every worker through five contacts of B still fails the first pair. Our two reports reach six and three contacts respectively. These are counts on the reciprocal working contacts. The conclusion concerns the recorded inputs with no independent clock or communication channel added.

## Why the two bits predict a duration comparison

Use the [order inequalities](COMMON_RATES.md#how-far-must-the-comparison-reach). At each station take the same nonzero nonnegative combination of uniform credit counts by contact radius, multiplying A's result by an unknown fixed positive gain r relative to B. Allow a fresh offset between stations per release. Require the observed strict order on the 520 releases. The [fitting examples](RELATIVE_GAIN.md#what-changes-with-one-percent) show these assumptions are consistent.

In fact the proof uses only the following four strict comparisons from releases 4716 and 5632. With L as in the order test and the factor r included at A, write

$$
 E=L(4716,3,4,3,5),\quad F=L(5632,4,5,4,6),\quad
 G=L(5632,7,5,7,6),\quad H=L(5632,7,2,7,3).
$$

For two negative reports put $D=27Q-37P$. On 26 of these 27 releases every individual ball satisfies $D\ge0$. The exception is 4505. If either report is positive put $D=4P-3Q$. For the remaining 17 cases each table entry is a lower bound on D for every uniform ball.

| Release | $0<r\le28/25$ | $r\ge28/25$ |
|---|---|---|
| 3142 | $(23E+3G+8H)/5$ | $4E+10H$ |
| 4505 | $(17F+19G)/4$ | $3G+6H$ |
| 5166, 5397, 6114 | $(11F+10G)/6$ | $3G+6H$ |
| Other releases with a yes | $(7F+4G)/2$ | $3G+6H$ |

The reader checks each inequality for radii zero through 100, covering every worker. Check the first column at zero and $28/25$, the second at $28/25$ and on the coefficient of r. Affinity in r suffices. Nonnegative combination preserves each inequality. For a fitting profile all four comparisons are strictly positive. Hence

$$
 \text{either yes}\implies Q/P<4/3,\qquad
 \text{both no}\implies Q/P\ge37/27.
$$

**Control.** The independent seven-contact example from [the same panel](COMMON_RATES.md) fits all 520 orders and agrees with the classifier on 42 of the 43 signs. On **3142** the prediction is reversed. In fact every independent profile through seven contacts has $Q/P\ge37/24$ there. Neither order alone nor the existence of the relay payments establishes which clock describes the measured duration.

## How far can separate profiles imitate this prediction?

A successful sign test alone leaves a short alternative. Let each station use its own fixed nonnegative mixture of the ball counts $N_i$. Minimize the larger of the two largest radii, requiring all 520 strict comparisons and the indicated predictions on all 43.

| Predictions required | Minimum | A at 5170 | B at 4720 | Largest yes ratio | Smallest no ratio |
|---|---:|---|---|---:|---:|
| Correct side of $41/30$ | 9 | $7N_9$ | $3(N_1+N_7+N_9)$ | $39/29$ | $33/23$ |
| Both stronger bounds | 10 | $2N_{10}$ | $N_7+N_9$ | $37/28$ | $31/22$ |

The minimum finite offset widths are 1 and 6. For the exclusions use the [order differences](RELATIVE_GAIN.md#two-releases-constrain-a-third) evaluated with separate clock profiles. Write $E=L(4716,3,4,3,5)$, $J=L(5397,7,2,7,3)$ and $K=L(5638,6,1,6,2)$. All three are strictly positive. With P and Q on 3142 the reader checks each coefficient at A and B separately.

* Through eight contacts, $5E+J+3K+41P-30Q\le0$.
* Through nine contacts, $47E+19J+19K+30(4P-3Q)\le0$.

The first excludes the required sign, the second the stronger yes bound. [Four intervals at B](FOUR_INTERVALS.md) provide a different test that excludes every independent B profile through thirteen if the common prediction is confirmed.

## One independent reading

Two unwrapped positive advances from the same calibrated standard at B suffice. Relative errors below $1/739$ on each preserve both signs because $30(37/27)/41=370/369$ and $30(4/3)=40$.

Alternatively use the [four binary scans](RELATIVE_GAIN.md#a-local-transition-reading) at B. Under the same matched preparation, positive gain and randomized setting assumptions, let $f(z)=(1+(1+z^2)^{-1})/2$ and let x denote the positive unscaled angle on P. Write $J=f(30xQ/P)-f(41x)$ and $V=f(40x)-f(42x)>0$.

* Either yes gives $J>12V/25$ by the first drop of the four-scan test.
* Both no gives $J<-V/19$. Indeed $30Q/P\ge370/9$. Subtracting the two fractions and bounding their denominators gives
$$
 \frac{f(41x)-f(370x/9)}{V}\ge
 \frac{(370/9)^2-41^2}{164}\frac{40^2}{41^2}>\frac1{19}.
$$

Averaging preserves these bounds with setting-independent gain fluctuations. These are conditional readout predictions. The records supply the two relay bits and the order, with no calibrated two-level or gravitational response.

Run **python3 -IBS relay_pair.py** for the exact comparison and **python3 -IB acquire_relay_pair.py** in the model environment to check the native records again.
