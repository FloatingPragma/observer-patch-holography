# Fourteen comparisons predict two observers’ later periods

**2a and 2b · Bounded Level 202, seed 1486.** Observers 19 and 40 ask whether their return periods differ. Fourteen answers identify which of 80 responses to expect. From then on they can predict **both periods** through 73 further windows, including the windows halfway through each operation. All 5,840 predictions per receipt priority held. The choice of sampling interval matters for the interpretation of those readings.

[Signed books](books.json.gz) · [Instructions](plan.py) · [Prediction check](check.py) · [Intermediate readings](GAP.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=half-rounds)

## What can 19 and 40 compare?

Use the [ring apparatus](../../README.md) with 19,203 extra units at each sponsor for 6,400 turns. Each counts three issues as one turn and records whether a payment returns from the ring before the next turn. Read turns 25–44, then move forward 64 turns at a time, ending at 6,361–6,380. Each word repeats five times in blocks of four with two returns per block. The shortest period is two or four. Match windows by ordinal. No equality of elapsed durations is assumed.

Write $X,Y=+1$ for period two and $-1$ for period four at 19 and 40 respectively. Keep only $Z=(X-Y)^2/4$ for the initial comparison. It is one if the periods differ. Across the 80 openings at every window, 12 have two long periods, 21 have only 19 short, 21 have only 40 short and 26 have both short.

A round consists of two operations 64 turns apart. Fund worker $i$ once, then each worker except $j$ once. A recipient uses its own receipt count, as detailed below. Repeat $(8,21)$ thirteen times. Starting with the opening window, take $Z$ at the fourteen round boundaries. The first thirteen bits distinguish 79 cases and the fourteenth separates the remaining pair. The [reader](check.py) builds this dictionary by finite calculation before opening the books. It withholds the funding at preparation, the intervening windows and all the later periods from identification.

Then use all 36 ordered choices of $(i,j)$ in ring order and a final single grant at 8. The reader predicts the full sequence, including 73 new period pairs per opening. Both priorities give identical pairs. Each release was also run in both traversal directions, with all eight signed words and grant positions checked. These are exact comparisons on a fixed menu. The two priorities and traversals are checks of the same predictions.

## Why can so few answers suffice?

Work modulo eight and ten respectively. The empty opening has label $(2,6)$. Each grant adds a pair from this table.

| Worker | 8 | 21 | 38 | 23 | 10 | 3 |
|---|---|---|---|---|---|---|
| Increment $g_i$ | (0,9) | (1,6) | (3,9) | (0,1) | (5,4) | (7,1) |

Try zero to five opening units in combinations with replacement in this order and retain the first opening for each label. All six increments sum to zero in this arithmetic. So a complete round changes the label by $g_i-g_j$.

For the accounting proof, weight each worker’s unspent surplus by its increment. For each door already passed in the current rotation add the worker’s weight minus the destination’s weight, using zero outside the ring. Add the constant $(0,2)$ for the starting doors. A payment cancels its own change in this sum. The three door corrections at each worker add to zero, and the two sponsor inputs cancel each other over each pair of service lanes. The label alone need not fix all details of a journal.

The [finite check](closure.py) establishes the extra fact needed here. Each recovered label has exactly one period pair. Start at the 80 openings after 24 turns. In the [two service lanes](../extend.py) allow any subset of the six workers to receive a unit each, once per worker, in any order with ties and arbitrary waits. At every cut allow the remaining grants to be omitted. After seven quiet turns check a four-turn cycle, read its two periods and allow a fresh operation. Empty grants allow any extra quiet turns. This closes on 253,368 combinations of worker configuration and remaining choices, with 332 configurations at the recovery cuts. In 53 cases six quiet turns are insufficient. The receipt grouping at 19 rotates the return word without changing its period.

Use the [receipt bounds](../EXTENSION.md) with the operation number $l$ counting each half separately. At 8 and 23 use $64l$ receipts from the respective sponsor. Elsewhere use the first receipt group reaching $48l+\lfloor(Mg)_u\rfloor$, where $g$ now counts earlier grants by worker and $M$ is circulant with first row $(14,21,9,6,9,21)/40$. The list can be prepared in advance. The opening has at most five units and the check bounds each surplus by four. At $64l-12$ the upper correction to the unrounded target before the first grant is $-9+5(21/40)+4<-1$. At $64l+16$ the lower correction is $12-2(4)-4=0$. All grants have arrived by then. Recovery by offset 23 leaves the entire reading clear of this and the next operation. This reasoning extends to any finite number of rounds with adequate funding.

## What would a random choice of rounds imply?

The measured sweep covers every starting label for every command once per priority, since each preceding command permutes the labels. That gives 2,880 complete transitions per priority. **The sweep has a prescribed order.** For the next inference assume instead a uniform opening and fresh independent uniform choices of $i,j$ at every round, allowing repeats.

For a function on labels put $Af(k)=\sum_i f(k+g_i)/6$. The reverse shifts give its adjoint under uniform weights. The round transfer is $T=AA^*$, a positive self-adjoint contraction. The table is connected and symmetric, so the uniform distribution is stationary and unique. Reversibility makes the two sides of a site reflection conditionally independent with the same conditional mean $h$ given the middle label. The reflected product averages to $\langle h,h\rangle$. For a gap between rounds it averages to $\langle h,Th\rangle\ge0$. This applies also to functions of the observed periods.

For centered $Z$ normalized to unit variance the first three correlations computed by composing this table are

$$
C(1)=391/3591,\quad C(2)=649/32319,\quad C(3)=827/166212.
$$

The second exceeds $C(1)^2$ and differs from $2C(1)^2-1$. This excludes a single exponential and a single undamped harmonic for that sampling law. The higher lags are predictions under independent choices. Counting the six equal net allocations only once changes the first correlation to $-431/12369$.

Two controls limit the inference.

* Keep the [intervening measurements](GAP.md) on the actual sweep. Even with constant one-window frequencies, the three-bit word 101 occurs 320 versus 312 times in 2,880 starts of each parity. Every nonconstant function of the pair fails a gap reflection test.
* On the [earlier menu](../MIDPOINT.md), a [weighted control](../CONTROL.md) has exact exponential decay at every available lag. It misses a three-window prediction entirely. [Replay the control](https://ldc.floatingpragma.ai/?view=openwave&experiment=missing-triple).

The positive transfer depends on the funded operations and their sampling. It provides no independent energy reading, quantum phase measurement or conversion from turns to physical duration.

Run `python3 -IBS check.py` and `python3 -IBS gap.py` here. To regenerate and compare all releases run `python3 -IB acquire.py`. The SHA-256 of the decompressed records is `8a423d7570a9fba767e335fca9397fcbfd68be9b24247d19a246ee9e45b54d09`.
