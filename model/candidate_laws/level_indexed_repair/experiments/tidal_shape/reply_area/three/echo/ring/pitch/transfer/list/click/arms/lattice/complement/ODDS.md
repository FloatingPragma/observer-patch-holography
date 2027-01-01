# Two short comparisons predict two longer ones

**2a · Bounded Level 202, seed 1486.** When 8 last paid outside the ring, observer 21's comparisons with 38 and 23 predict its odds ratios with 10 and 3. The prediction also works when either end of the path is favored. **Keeping all cases instead of checking 8's last payment reverses the sign of the association at distance three.**

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=last-odds) · [Exact reader](odds.py) · [Counting proof](FOREST.md) · [Bills](stops.json.gz) · [Books at 59](shift59.json.gz) and [83](shift83.json.gz)

## What to count

Use the [same 80 openings and four cuts](FOREST.md#a-comparison-across-the-ring) at 8's receipts 24 through 27 from 19. Check 23's count from 40, hold the sponsors on copies and finish the first discharge. Keep the 144 of 320 cases where 8 last paid 19. Follow the remaining path **21, 38, 23, 10, 3**. Each records one if its last payment went forward around the ring, zero otherwise. For 3, forward means paying 8.

| Partner of 21 | Steps | 00 | 01 | 10 | 11 | Odds ratio |
|---|---:|---:|---:|---:|---:|---:|
| 38 | 1 | 84 | 26 | 21 | 13 | 2 |
| 23 | 2 | 80 | 30 | 24 | 10 | 10/9 |
| 10 | 3 | 78 | 32 | 24 | 10 | 65/64 |
| 3 | 4 | 68 | 42 | 21 | 13 | 442/441 |

Multiply the 00 and 11 counts and divide by the product of the 01 and 10 counts. Only the first two rows enter the calculation below. This is a retrospective test on exact panel frequencies. The longer rows reuse the same histories. Without the condition on 8, the counts with 10 are 168, 64, 64, 24 and the ratio drops to **63/64**.

## Why the boundary cancels

The outside payment rules out both cycles around the ring. In the [last-payment count](FOREST.md#which-comparisons-have-positive-transfer), an initial zero has two choices and an initial one has one. A zero immediately after a one has just one choice. Thus the number of copies of a word is its initial factor, 2 or 1, times the product of successive entries of

$$
T=\begin{pmatrix}2&1\\1&1\end{pmatrix}.
$$

This transfer is symmetric positive definite. Summing over intermediate bits gives $T^d$ at distance $d$. Summing the path outside the pair only multiplies rows and columns by positive factors. The odds ratio cancels those factors, even if the two ends are weighted differently and independently.

For a common symmetric two-by-two transfer with positive entries and positive determinant, divide by the square root of its determinant to obtain $M$. Define $D_d=1/\sqrt{\mathrm{odds}_d-1}$. Since $M^d$ has determinant one, $D_d$ is its off-diagonal entry. Cayley–Hamilton gives

$$
D_0=0,\qquad D_{d+2}=(\mathrm{tr}\,M)D_{d+1}-D_d.
$$

The first two ratios give $D_1=1$ and $D_2=3$, so the trace is three. This predicts $D_3=8$ and $D_4=21$, hence the last two ratios. The eigenvalue ratio is $(3-\sqrt5)/(3+\sqrt5)$ per worker. No elapsed time or energy follows from this spatial ratio.

## Change one end

The five readings are asymmetric. The first worker reads one 34 times and the last 55 times. Fix the last bit to zero. The remaining four now have identical end factors $(2,1)$, their word counts equal the reversed counts and they read one 21, 24, 24 and 21 times in 89 cases. Fix it to one instead and the 55 cases lose that symmetry. **All six pairwise odds ratios on the four workers stay the same in both tests.** The reader checks all pairs on both path lengths, with each of the six workers as the outside payer and in both orientations, against both paces and both receipt priorities.

## What if reflection exchanges left and right?

The [three-worker exclusion](NEIGHBORHOOD.md#why-the-check-covers-every-local-rule) on the full 320 cases also covers a common deterministic detector whose answer transforms by an involution under reversal with left and right exchanged. The all-outside list occurs and is fixed by this reflection. Its answer is therefore fixed too. Testing equality to that answer gives a reflection-invariant bit, nonconstant whenever the detector varies. Positivity for every joint reading would imply positivity for this bit, which the exclusion rules out. The conditioned path above has a different preparation.

Run `python3 -IBS odds.py` here.
