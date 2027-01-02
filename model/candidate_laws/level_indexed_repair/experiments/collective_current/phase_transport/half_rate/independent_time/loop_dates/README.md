# When does U see one frequency?

**2a and 2b · OW-03 · Retrospective.** On five [free releases](../PASSIVE.md), the [two signed currents](../JOINT_CURRENT.md) fit one sinusoid at equally spaced intake ends. Date those same ends by counting every receipt at U and **no single frequency fits**, even allowing missed turns. Keeping the intermediate readings distinguishes the two intake priorities.

Run `python3 -IBS read.py` here. The [reader](read.py) uses the [settled books](../passive.json.gz), address map and oriented circuits. At each receipt of U (65180 on the patches, 2034 on the sphere), extend the 24 local prefixes back through matching payments by link ordinal and payload. Stop at the panel boundary. Sum issues around each circuit minus issues in reverse. The retrospective comparison checks all seven differences at intake ends against the [original reader](../joint_current.py) on all 576 releases. There are no commands after release.

## Same four readings, two clocks

Let $Q$ be the cumulative counts on circuits 1 and 5 relative to intake $S_4$ at credit 12. At successive intake ends $P_5,S_5,P_6,S_6$ the differences of $Q$ are $(s,0),(0,s),(-s,0),(0,-s)$.

| Opening | $s$ | U credits at the four ends | Gaps between opposite samples |
|---|---:|---|---|
| 1, 12 | +1 | 14, 16, 17, 18 | 3, 2 |
| 54, 71, 84 | −1 | 13, 14, 16, 18 | 3, 4 |

On both bounded Level 202 patches and both priorities this cycle repeats through $S_{10}$, credit 30. The other 91 openings alternate sign on these patches.

Fit either the four cumulative readings or the four differences by $a+b\cos(\omega t)+c\sin(\omega t)$ with arbitrary fixed two-vectors. Each set forms a nondegenerate parallelogram, so the map from the circle must be invertible. The inverse parallelogram lies on a circle. Its opposite vertices are antipodal. On uniform credits both listed gaps must therefore advance phase by $\pi$ modulo $2\pi$. Subtracting forces $\omega=0$ modulo $2\pi$, a contradiction.

Equal intake spacing fits by quarter turns. [Separate passage comparisons](../MIDPOINT.md) support that spacing under explicit assumptions. If positive credit durations can vary and each intake gap advances less than a full turn, the first and third gaps must last equally long by antipodality. One spans twice as many credits. The longest credit must last at least twice the shortest. Splitting equal intake intervals evenly attains this. With missed turns there is **no such bound**. Give each gap of $d$ credits duration $d+1/(4N)$ divided equally, with $\omega=2\pi N$ for positive integer $N$. The ratio approaches one.

## Read every receipt instead

For opening 1 on either Level 202 patch, U's cumulative pair at credits 12 through 18 is

| Priority | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|---|---|
| Ordinary | 0,0 | 2,0 | 1,0 | 1,1 | 1,1 | 0,1 | 0,0 |
| Reversed | 0,0 | −1,0 | 1,0 | 0,−1 | 1,1 | 0,1 | 0,0 |

Three distinct collinear points and a fourth off the line exclude a single affine sinusoid **under any dating**. An ellipse intersects a line at most twice. The reader checks this obstruction on all five openings, including Level 5.

On uniform credits the first six values predict all remaining values through credit 30 by repetition on both patches. Exactly **three** sinusoidal frequencies plus an offset suffice and are necessary. The six-point Fourier coefficients at 1, 2 and 3 cycles per six credits are all nonzero as vectors. Even two arbitrary frequencies cannot suffice. The six-step difference would be a sum of at most four distinct exponentials after merging aliases. Four consecutive zeros force every coefficient to vanish by Vandermonde invertibility. Every active exponential must then be a sixth root of unity, leaving two frequencies unable to cover all three frequency classes $\{1,5\},\{2,4\},\{3\}$.

This is a finite record. Openings 54, 71 and 84 first break repetition at credit 33 or 34 depending on priority. The other two last through the check at 36. On the complete Level 5 sphere all five fail by credit 24. Intermediate prefixes depend on processing order within an intake and need not correspond to separate physical arrivals. The test constrains a fixed linear readout and its sampling. A directed classical cycle remains possible. Neither a proper-time unit nor a particle frequency follows.
