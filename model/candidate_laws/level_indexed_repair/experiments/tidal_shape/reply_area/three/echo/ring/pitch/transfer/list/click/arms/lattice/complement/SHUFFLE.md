# Does changing the order restore a reversible transfer?

**2a · Bounded Level 202, seed 1486.** Observers 19 and 40 compare their periods once per full round at the [original pace](README.md). The measured [fixed sweep](EVEN.md) fails a necessary test at two rounds. Uniformly reshuffling all 36 commands would restore stationarity and time reversal within the sweep. It would pass that test and fail another within **five readings**.

[Reader](shuffle.py) · [Original sponsor records](books.json.gz) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=shuffle-rounds)

## The same first measurement, three different predictions

Take the 80 openings equally often. Put $v=40Z-21$ where $Z$ is one for different periods and zero for equal periods. Normalize the lag products by the mean square 399. Count $(i,j)$ as a distinct command even when two commands have the same net effect.

| Correlation | Recorded order | Shuffle without replacement | Fresh choices with replacement |
|---|---:|---:|---:|
| $C(1)$ | 391/3591 | 391/3591 | 391/3591 |
| $C(2)$ | −439/2793 | 353/25137 | 649/32319 |
| $C(3)$ | −89/2261 | 563/142443 | 827/166212 |
| $C(4)$ | 169/4389 | 169/92169 | 30887/20942712 |

The first column uses every available start in the 80 histories. The other columns are exact predictions of two specified sampling rules using the [proved response](closure.py). The reader checks the 80 complete comparison sequences against the original sponsor books. Neither random source was observed.

For a shuffle, the opening is independent of the order. Conditional on any order, the response label at any fixed position is still uniform because each command permutes the 80 labels. Every block of $d$ commands is a uniform ordered sample without replacement. Reading backwards reverses the order and exchanges $i$ and $j$ on each card, giving the same probabilities. This proves stationarity and reversal of all windows that fit. The increments commute, so the final displacement depends only on the subset. The reader sums over subsets by including or skipping each of the 36 cards.

## A test at the middle reading

Form the two scores $v_2-8v_1+8v_0$ and $v_2-8v_3+8v_4$. For either stationary menu their mean product divided by 399 is

$$
1-16C(1)+80C(2)-128C(3)+64C(4).
$$

This gives **−1263/174097** for shuffling and **+842599/2617839** for fresh choices. The coefficients were chosen after computing the moments. Any stationary self-adjoint transfer representing these moments as $C(d)=\langle u,T^d u\rangle$ would give the squared norm of $(I-8T+8T^2)u$. Shuffling therefore fails even though all four correlations are positive.

In recorded order, averaging the score directly over all five-reading windows gives **−1071/209**. Pooling separate lags uses different starts at different lags and gives a different result here.

## A limit for every ordering

Every complete sweep returns the response label to its starting value, since $\sum_{i,j}(g_i-g_j)=0$. A fixed scalar of that label therefore has $C(36)=C(0)$ for any ordering and any opening weights, using one common centering and scale. For a positive self-adjoint contraction this would force all spectral weight onto eigenvalue one and $C(1)=C(0)$. Under stationary sampling this requires identical successive readings almost surely. So changing the order or refining a reading of the same label cannot yield a changing positive transfer on the complete sweep. A deterministic feedback rule on a finite closed register also recurs under any stationary distribution, by the same argument with a common multiple of its cycle lengths.

These are constraints on exact correlations for specified preparations. They leave open longer memories, other clocks and genuinely different sources of commands. They supply no physical time or energy calibration.

Run `python3 -IBS shuffle.py` here.
