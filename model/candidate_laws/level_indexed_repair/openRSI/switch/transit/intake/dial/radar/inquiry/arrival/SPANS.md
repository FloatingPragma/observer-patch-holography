# Which observer's interval contains the other?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Three receipt ticks at 23 can surround one at 40. Later in **the same history**, one tick at 40 surrounds three at 23. A reading at 21 predicts the switch on a fixed budget. A [work measurement at 38](THRESHOLD.md) removes the need to be told that budget.

[Signed books](spans.json.gz) · [Third observer](further.json.gz) · [Comparison](spans.py) · [Sharp bound](gaps.py) · [Timing counterexample](CONTRAST.md)

## Read the contacts

Use the [eight observers](LEDGER.md) in order 19, 8, 21, 38, 23, 10, 3, 40, opening doors 00020001, reversed intake priority. All have one unit except 38, which starts empty. Fund 40 first, then 19. They have enough to issue three payments at every opportunity during the comparison. At observer 38, give $a$ units after the intake reaching receipt $7+3n$ and $b$ after $8+3n$. Count from one on each local book. A receipt advances its owner's clock. A signed issue does not add a receipt.

At 23 take receipts $s$ to $s+3$, with $s=23+6n$. At 40 take $r$ to $r+1$, with $r=8+2n$. At $n=0$ these are the two orders.

| Split at 38 | Earlier → later, using receipt numbers at the named observer |
|---|---|
| 1 then 5 | 23 at 23 → 40 at 8 → 40 at 9 → 23 at 26 |
| 2 then 4 | 40 at 8 → 23 at 23 → 23 at 26 → 40 at 9 |

Match the outgoing and incoming payments on each directed door by ordinal. On receipt, retain the largest known credit of each sender and its predecessors. A mark at least $j$ certifies a path from receipt $j$ of that observer. The check uses positive evidence in **both** directions, at opposite ends of the intervals.

## What 21 can tell before either interval starts

On the six-unit preparation, observer 21 checks its receipts 8, 11, 14 and so on until the payer is 38 instead of 8. Call this receipt $e=8+3n$. The signed prefix at 21 through $e$ is identical across the seven splits for each $n$. Even the incoming payment comes from the same entry $17+6n$ at 38. Read the carried credit of 40.

| Credit of 40 at 21 | Payer at 23 on receipt $s-5$ | Credit of 23 at 40 on receipt $r-2$ | Later outer interval | Cases |
|---|---|---:|---|---:|
| $5+2n$ | 10 | $s-5$ | 40 | 50 |
| $6+2n$ | 40 | $s-6$ | 23 | 20 |

Each column gives a separate predictor on this menu. All three events precede both starts by recorded paths. The native instrument registers 40 with 21 or with 23 on copies. All eight signed books coincide across registrations and both traversal orders. Replaying the payments reproduces every registered mark. The comparisons use the causal past, without assuming that the other observers already received a written forecast.

The [side experiment](SIDE.md) suggested the zero versus early-six comparison. The same order held at seven further positions for the baseline and all five splits with at least two units early. Delaying five or six of the units defeated a prediction from the payer at 21 alone. The carried-credit rule was then checked on a second registration at all eight positions and extended to two later ones. The other two predictors in the table are retrospective. With only five units early and none later, even the eight reconstructed maxima and signed prefixes through all three predictors agree with six early, yet the order changes. See the [budget test](THRESHOLD.md).

## A sharp duration bound within one run

Take $n\ge2$ with at least two of the six units early. Compare the same spans two positions earlier ($n-2$) and now ($n$). All 40 such preparations reverse order. They give eight different sets of signed books, one per position. Let $A$ and $B$ be the early and late durations of the three ticks **at 23** in any description giving strictly increasing local dates and preserving the payment order. Compare durations in one common unit within this history. Origins are arbitrary. No flight or waiting time needs to be the same on two visits.

* Earlier, the span at 23 strictly contains 40's signed word **3120120312**. Digits 0–2 are issues and 3 is a receipt. There are eight issues, hence seven complete issue gaps.
* Later, the span at 23 is strictly inside **201203** at 40. From the first issue through the next issue just after that word there are five issue gaps.

Let $m$ and $M$ be the shortest and longest of these twelve issue gaps at 40. Then $A>7m$ and $B<5M$. In particular

$$
\frac{A}{B}\frac{M}{m}>\frac75.
$$

Uniform issue spacing at 40 forces the earlier three ticks at 23 to last over 40% longer. More generally the largest-to-smallest ratios among the six receipt gaps at 23 and the twelve issue gaps at 40 have product above $7/5$. At least one ratio exceeds $\sqrt{7/5}$. Even if all one knows is that the repeated subword **201203** takes the same duration at 40 on the two occasions, $A>B$ follows.

**Sharpness for order alone.** Give consecutive issues of 40 unit spacing. Use as local origin the first of the eight issues in the early comparison, then the first of the six in the late comparison. The last issue before and first issue after each receipt, by recorded paths, give the following open brackets in those units.

| Span | Start | +1 | +2 | +3 |
|---|---|---|---|---|
| Earlier | (−2, 0) | (1, 6) | (4, 6) | (7, 12) |
| Later | (0, 5) | (0, 5) | (3, 5) | (3, 5) |

Place the four early receipts at equal spacing from $-\epsilon$ to $7+\epsilon$, and the late four from $\epsilon$ to $5-\epsilon$. Every bracket holds for $0<\epsilon\le1/2$. All paths into or out of 40 use 23, so the direct contacts give the full brackets. The two groups are disjoint and ordered. Insert the remaining finite events in causal order between assigned dates. This brings the product arbitrarily close to $7/5$. No uniqueness of the reconstructed dates is claimed.

## Could ordinary service account for the reversal?

Yes. On all 70 six-unit trials and ten baselines the [timing checker](../relay.py) fits equal sponsor issue spacing 1,000 and a common issue-to-entry delay, both at 10 and at 400, in illustrative units. It verifies every local entry and every payment. The earlier order on a baseline gives spans 8,999 at 23 and 6,000 at 40. With six units and at least two early they become 3,001 and 6,000 at the test position. Both assignments are controls. Only the order and the resulting bounds have been established. No conversion into proper time, range or gravitational dilation follows.

Run `python3 -IBS spans.py` here. With model dependencies, run `python3 -IB span_native.py` and `python3 -IB further.py` to reproduce the records. The first archive covers $n=0,1,2,4,8,16,24,30$ with 600 units per sponsor and 160 sponsor turns. The second repeats the six-unit and zero cases, adding $n=61,100$ with budgets and windows doubled and tripled respectively. The counts describe related experiments on a bounded apparatus.
