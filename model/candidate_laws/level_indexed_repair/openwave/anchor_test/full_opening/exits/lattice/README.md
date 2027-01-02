# One flight pays every working contact

[Can seventeen loop readings predict a frequency?](repeat/README.md)

**1 and 2a · OW-02, OW-04 and a lattice test · Retrospective.** Release one unit at 26. Ask every worker to obtain a receipt from each working neighbour during that flight. The minimum extra bids are **2, 1, 1, 0** from neither, either or both prepared sites on openings **1744 and 519**. Seven individual listeners also give these prices on their third receipt.

## Predicting the flight from earlier books

Use the [same Level 0 preparations](../TWO.md) and [signed books](../two.json.gz). Read each next door after settlement and cleared bids. One unit moves along a chain of matched issues and receipts until collection. Each listener counts receipts on its own book.

For a start at $r$, list each worker’s next $d$ doors, with $d$ its number of working neighbours. Test two conditions.

1. Each list goes to all working neighbours exactly once.
2. From every other worker, following the **last** doors leads to $r$.

Then the next 108 payments use every directed working contact exactly once. Follow the lists until stuck. Only $r$ can get stuck, since any other worker would have received more than its degree. At this return, unused incoming and outgoing counts balance everywhere. An unused list entry leaves the last door unused too, hence an unused outgoing door at its destination. Following last doors would reach an unused door at $r$, impossible. Conversely a full tour must use these lists. Each last departure except at the root leads to a later departure or to the root, so the test is exact.

Calculate up to five prefix transfers from the settled doors and test for a tour at each point. No flight ticket enters this calculation. The detector and search limit were chosen after seeing the records.

| Opening | Sites A, B | Prefix to the first passing root | Repeat after the tour |
|---|---|---|---|
| 1744 | 34, 37 | 26 → 25 | 10 working transfers, then collection at 33 |
| 519 | 33, 34 | 26 → 25 → 8 → 25 → 26 → 17 | 14 working transfers, then collection at 35 |

Both orders pass. The tour restores the doors at three-neighbour workers. At two-neighbour workers the collector comes next. Thus the route from the root repeats until it reaches the first such worker, where the next payment goes to collection. The checker compares the repeats and their endpoints to the actual books. Among 114 eligible pairs and six preparations per pair, only these two had a full 108-contact tour anywhere. Some settings share blanks or singles.

## A second price comparison

| Opening | Blank | A | B | AA | BB | Most with any single bid |
|---|---:|---:|---:|---:|---:|---:|
| 1744 | 38 | 65 | 38 | 65 | 42 | 77 |
| 519 | 47 | 50 | 47 | 52 | 61 | 85 |

These are total working receipts, even counting preparation. No single bid buys 108. The [clearance count theorem](../README.md#why-these-are-the-minimum-prices) preserves this exclusion under rescheduling. Buying each missing grant before release attains the tour. Both duplicate controls fail.

Among the 32 workers with three working neighbours, ask whose third receipt is guaranteed by the tour while blank, singles, both duplicates and all single bids fall short. Twenty qualify at 1744 and ten at 519. The intersection is **10, 12, 15, 16, 18, 27 and 31**. At 519 listener 13 drops out, retaining the failure of the earlier fixed pair. These retrospective witnesses share one job. Their savings cannot be added. A universal energy conversion remains open.

## The apparent random walk fails after one step

Give equal weight to the 108 consecutive payers starting at the root. Use the two disjoint neighbourhoods consisting of 13 or 16 and its three neighbours. Let $X$ be their two indicator readings. For joint readings whose entire shifted window fits in offsets 0–10 or 0–14 respectively, each translated distribution agrees using the measured continuations without wrapping.

The one-step table is exactly reversible, one count per directed working contact. A memoryless walk using that table predicts $37/6$ for both diagonals of $K_2$, where $K_j=108 E[X_t X_{t+j}^{T}]$. The prediction sums the squared number of neighbours inside the detector divided by the working degree at each intermediate station. Both flights disagree.

| Opening | $K_0$ | $K_1$ | $K_2$ | $K_3$, row by row |
|---|---|---|---|---|
| 1744 | $12I$ | $6I$ | $5I$ | (2,0), (2,3) |
| 519 | $12I$ | $6I$ | diag(5,3) | (3,0), (2,0) |

For a positive self-adjoint Euclidean transfer $T$, the reflection form $\langle (3T-2)f,T(3T-2)f\rangle$ must be nonnegative. The symmetric part of $4K_1-12K_2+9K_3$ is respectively
$\left(\begin{smallmatrix}-18&9\\9&-9\end{smallmatrix}\right)$ and
$\left(\begin{smallmatrix}-9&9\\9&-12\end{smallmatrix}\right)$.
Both are negative definite. Centring subtracts a positive semidefinite matrix. Thus **every nonconstant centred reading of these three alternatives** (near 13, near 16, elsewhere) fails. This concerns shifts along a matched payment chain. It assigns no elapsed time to those transfers.

Run `python3 -IBS read.py` here. It verifies the archive digest, replays the selected records and checks the predictions. The [parent checker](../two.py) audits eligibility and the original census.
