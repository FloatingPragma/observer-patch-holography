# Two local surveys on one release

**2a and 2b · OPH-15 and OW-26.** How much can two neighbours deduce before anyone pays to measure distances? X and Y compare their own receipt patterns. Given the contacts at the inlet, they recover the response to separate purchases at six stations. Their local work surveys give equal volumes. At Y the next comparison leaves more uncertainty about the last issue and gives a smaller [enclosing surface](SURFACE.md). All three neighbours of each centre are working observers.

**[Follow-up with the input on the other side](TRANSFER.md)** · The local journals now calibrate the inlet. The entropy comparison depends on which entrances the observers sample.

[Predict Y’s next 216 receipt and issue pairs](FUTURE.md) · [Plan before acquisition](PLAN.md) · [Local test proposed after acquisition](LOCAL.md) · [Books](books.json.gz) · [Native comparison](acquire.py) · [Reader](read.py)

## Who saw what?

| Placement | X and its neighbours | Y and its neighbours | Observer marking entrances | Payer |
|---|---|---|---|---|
| Level 2 | 38 hears 37, 35, 33 | 33 hears 0, 96, 38 | 7 | 4 |
| Bounded Level 202 | 12 hears 25, 27, 5 | 5 hears 0, 14, 12 | 3 | 8 |

The [plan](PLAN.md) numbers **positions** on these two placements alike. X occupies position 0 and Y position 3. Observer 0 on bounded 202 occupies position 6. Both are induced trees with outlets to a collector. The tree was chosen for the predicted volume match. These are prepared instruments on the reference law.

Give each worker one resident and position 15 an additional 900,000 units at opening. No further grants. Each observer counts its own receipts and identifies the payer. After discarding 100 receipt and issue pairs at each centre, the [local reader](local.py) finds the shortest exact period on the first three quarters of each remaining word. The period predicts every pair in the remaining quarter.

| Reader | Receipts per period | Full three-door turns | Receipts by neighbour in table order | Withheld pairs |
|---|---:|---:|---|---:|
| X | 63 | 21 | 7, 9, 47 | 424 |
| Y | 2,538 | 846 | 1,831, 329, 378 | 980 |

Eighteen X periods account for one Y period in both directions. X pays Y 18 × 21 times and hears from Y 18 × 47 times. This matches crossings without identifying elapsed durations. The repeated words and the runs at both priorities and traversals are dependent checks.

## From two books to six predictions

On a cleared copy with the feeder removed, let $M_{ij}$ be the turns at $i$ per unit granted at $j$ for purchases restoring every door. Counting payments gives $M=(3I-T)^{-1}$ for the contact adjacency $T$. A branch receiving only from its parent makes $r$ turns per parent turn. Each complete turn pays each neighbour once, so eliminating the children gives $r=1/(3-\sum r_{\rm child})$.

For the free run use complete repetitive cycles with zero net change of stock and hands on the passive branches. The local counts give $r_1=7/21$, $r_2=9/21$ and $r_8=329/846$. For a purchase the inlet branch ends at 7 through 6, hence **the supplied inlet layout** gives $r_6=1/(3-1/3)=3/8$. Using all three raw Y fractions as passive ratios would make their sum three and the inferred response singular. X hears the effect of the powered input too. For a purchase its branch toward Y has $r_{Y|X}=1/(3-r_6-r_8)$. The reverse ratio $1/(3-r_1-r_2)$ agrees with $378/846$.

For centre $b$ and neighbours $i,j$, compare relative work by

$$G_{ij}=M_{ij}-M_{ib}-M_{bj}+M_{bb}
=\delta_{ij}r_i+\frac{(1-r_i)(1-r_j)}{\sum_k(1-r_k)}.$$

Indeed after eliminating the branches beyond the neighbours the remaining inverse response has diagonal $3,1/r_1,1/r_2,1/r_3$ in local order, with $-1$ on the three links. Inversion gives the formula and $G\mathbf1=\mathbf1$. This step uses two books, the stated topology and the turn rule. Closure of the branches is independently checked below.

On the twelve working positions, prime with one extra each and clear. On copies X pays 865 and hears 161, 207, 216 returns in 483 turns. Y pays 6,055 and hears 1,269, 1,316, 1,512 in 3,384 turns. Each hears exactly the predicted ratios. One unit less in either case fails to restore the doors. Six separate grants of 12,110 at positions 0, 1, 2, 3, 6 and 8 restore every door and reproduce both local matrices entry by entry.

**Further check after inspection.** The same branch ratios give the central response by inverting the two-by-two matrix with diagonal $3-r_1-r_2,3-r_6-r_8$ and off-diagonal $-1$. Multiply by each outer station’s ratio at either end, adding $r_i$ to its own diagonal. All 36 entries agree. For example a grant at 6 gives $12110 r_2 M_{03} r_6=486$ turns at 2.

Can these surveys use one flat three-dimensional chart with squared distances $M_{ii}+M_{jj}-2M_{ij}$? Project positions 2 and 6 off the plane of 0, 1 and 3. Their residual squared lengths are $987/1919$ and $1833/3838$. Their residual inner product is $180/1919$. In three dimensions the residuals must be collinear, yet the determinant is $9/38>0$. This excludes this one flat reading of the joint purchases. Each local chart still fits, and the calculation decides neither curved geometry nor the physical ruler.

## Which events can be compared?

Y hears 1,831 payments from 6. On one closed cycle the turns at 6 and 7 satisfy $3t_6=t_7+t_Y$ and $3t_7=t_6+N$. Thus the inferred number of entrances per Y period is $N=8(1831)-3(846)=12110$. Position 7 independently dates entrances by receipts from 12. It records 19,173 on Level 2 and 19,172 on bounded 202 with no overlapping trips. The shorter feeder in the plan gives 3,346 entrances and zero or two overlaps respectively. We exclude that control from the separated-trip analysis.

After the first 512 entrances the reader matches each payment by payer, recipient and ordinal through the twelve books. It compares the last issues immediately before each of the next 12,110 entrances, then verifies the return of all twelve last doors. In 10,279 trips neither centre writes, 985 reach only Y and 846 reach both. Once registered, the 846 Y-to-X payments fix the cyclic alignment of the crossing indicators. Shifting one side by one entrance either way gives 1,692 disagreements. A check for mutual last issues alone detects only one sign of that shift. Individual entrance labels require the path records. The two local periods alone determine frequencies under the stated cycle assumptions.

Mark a contact when either endpoint last paid across it. The diagonals, principal two-by-two minors and determinant of each $G$ predict the single, pair and triple frequencies. These are the exact counts in 12,110 comparisons.

| Centre | Singles | Pairs in order 12, 13, 23 | Triple | Conditional entropy in nats |
|---|---|---|---:|---:|
| X | 7,042 / 7,398 / 7,482 | 3,754 / 3,838 / 4,194 | 1,974 | 0.723194613 |
| Y | 7,185 / 7,237 / 7,482 | 3,742 / 3,987 / 4,039 | 1,974 | 0.723797286 |

The [exhaustive check](orbits.py) partitions all 108,990 last-door configurations without mutual issues into nine separate cycles of 12,110 per placement. Every cycle gives this table. For each of 26 allowed triples of neighbour reports the centre uses each available door equally often. With three working neighbours the [contact bound](../four/turns/ENTROPY.md) applies unchanged since every incoming choice removes one option. Equality gives $H_Y-H_X=18\ln(3/2)/12110$.

The [surface calculation](SURFACE.md) shows exactly which projected areas transfer and why a common surface coefficient needs a separate test. The measured entropy concerns the last choice conditional on neighbour reports. Establishing physical entropy, proper area, clock calibration and the response to a weighed source remains open.

## Replay

Run from here with assertions enabled. Only the last command needs the repository environment with NumPy and the native engine.

```sh
python3 -IBS read.py
python3 -IBS orbits.py
python3 -IBS surface.py
python3 -IB acquire.py
```
