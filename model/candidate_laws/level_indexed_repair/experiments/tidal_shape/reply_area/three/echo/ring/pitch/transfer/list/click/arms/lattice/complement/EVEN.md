# Full rounds in the recorded order

**2a · Bounded Level 202, seed 1486.** The [independent choice experiment](README.md#what-would-a-random-choice-of-rounds-imply) and the prescribed sweep give the same first correlation of the period comparison. Their second correlations have opposite signs. Even keeping only full rounds, **no nonconstant scalar function of the period pair has the correlations of a stationary self-adjoint transfer on these exact sweep frequencies**. This holds at either alignment, at all three tested paces and for mixtures of the panels with fixed weights.

[Reader](even.py) · [Original sweep](books.json.gz) · [Reversed command lists](CADENCE.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=round-lags)

## First test

Observers 19 and 40 compare their local return periods. Write one if they differ, zero otherwise. Use the [original windows](README.md) or the centers found in the [later experiments](CADENCE.md). Read the 37 pairs from index 26 to 98 in steps of two. Each starting index has all 80 openings once. The two receipt priorities give the same joint sponsor records. The checker counts them once. These are overlapping comparisons within 80 histories per pace.

Center the comparison by subtracting $21/40$ and normalize to unit variance. Average the products at each lag over all possible starts.

| Full rounds apart | Independent choices, by composition | Actual command order, either list |
|---|---:|---:|
| 1 | 391/3591 | 391/3591 |
| 2 | 649/32319 | −439/2793 |
| 3 | 827/166212 | −89/2261 |

A stationary transfer of the form $C(k)=\langle v,T^kv\rangle$ with self-adjoint $T$ requires $C(2)=\langle Tv,Tv\rangle\ge0$. The prescribed laboratory sequence fails this condition. The same comparison also fails if we shift the start to index 27. At lag two this gives $-89/931$ for the original list and $-379/2793$ for the reversed list.

This is distinct from the [four-window gap test](GAP.md). At half-round spacing its total for the comparison is −82 on all starts and −88 on even starts, hence **+6** on odd starts. Passing one reflection inequality does not guarantee all of them.

## Could a different reading work?

For each alignment and command list take all pairs of readings separated by **2, 12 or 14 full rounds**. These lags were selected after inspecting the original sweep and searching combinations on its response table. There are $35+25+23=83$ starting positions per opening in this pool. Count each available pair once. The weights of the three lags matter.

Use codes 0 through 3 as in the [round test](OFFSET.md). Write $P$ for the four-by-four count matrix of ordered pairs, $c=(12,21,21,26)^t$ for the counts at each position, and

$$
H=80(P+P^t)-166cc^t.
$$

For any four real readings $f$, $f^tHf$ equals 160 times the sum of products centered at $c^tf/80$. All row sums vanish. Subtracting the last reading from all four therefore reduces the test to the leading three-by-three matrix. Its leading principal minors alternate in sign.

| List and first index | First | Second | Third |
|---|---:|---:|---:|
| Both lists, 26 | −3,744 | 9,878,400 | −22,901,414,400 |
| Original, 27 | −2,624 | 12,516,160 | −5,971,366,400 |
| Reversed, 27 | −4,544 | 16,959,040 | −57,672,921,600 |

The reduced matrix is negative definite in each case. The pooled sum is strictly negative for every nonconstant reading. Every even lag of a self-adjoint transfer would contribute a squared norm. This excludes that identification of the exact correlations. A finite sample drawn from a positive stochastic model can still give negative empirical correlations. A description that keeps the command history can predict the sweep, and the independent menu retains its proved positive transfer. No spectrum was inferred.

Run `python3 -IBS even.py` here.
