# Two rhythms in one bill

**2a · P can read relative phase without a starting mark.** A full turn costs seven extra units on all four releases. Even the price autocorrelation at every lag gives identical answers on two of them. Keeping the order of adjacent changes and squaring just the earlier one separates all four.

Use the [same purchases](../WORK.md) on copies at groups 24 through 32. P is 662994 or 1728332. Each group includes one receipt from H. Each purchase funds 360 issues at P with all returns stopped. Let $b_j$ be the increase in requested fresh units from one purchase to the next, with $j=0$ at the first increase. Take the eight increases in order, treating the last and first as neighbours.

| Release | Setting $k$ | Changes at 662994 | $\sum_j b_j^2 b_{j+1}$ | Relative harmonic reading |
|---|---:|---|---:|---:|
| Free | 0 | 01111012 | 5 | $-1+2i$ |
| Two at F after 16 | 1 | 01201021 | 6 | $-3$ |
| Two at F after each of 2 and 5 | 2 | 02101111 | 7 | $-1-2i$ |
| Two at Y after 16 | 3 | 11102011 | 4 | $1$ |

The second placement starts one group earlier in each cyclic word. Both final columns agree exactly. The integer column minus five, reduced modulo four, gives $k$. This retrospective test needs neither payment addresses nor knowledge of which group came first. It needs the direction in which the groups were recorded.

## What the power spectrum loses

Settings 0 and 2 reverse each other's price word up to a shift. All eight sums $\sum_j b_j b_{j+\ell}$ are therefore the same on both, namely $9,5,5,7,6,7,5,5$. Every cyclically averaged polynomial of degree at most two in these changes is a linear combination of those sums, the total and a constant. **Degree three is sufficient and necessary within that class.** A nonlinear detector on pairs or the [seven successive parities](../WORK.md#reading-the-two-phases) can also distinguish them.

For the last column let $t=\exp(-i\pi/4)$, $z=\sum_j b_jt^j$ and $h_2=\sum_j b_jt^{2j}$. On the [addressed records](../../README.md), the increase is $2-s_j-f_j$ with slow word 10010100 starting at $x$ and fast word 1110 starting at $x+k$. Summing gives

$$
z=(\sqrt2-1)t^{-x},\qquad
h_2=(-1+2i^{k+1})t^{-2x},\qquad
\frac{h_2\overline z^{\,2}}{|z|^2}=-1+2i^{k+1}.
$$

The term $-1$ is the slow word's own second harmonic. Subtract it before reading the fast phase. A change of starting group cancels from this ratio. The first harmonic alone recovers $x$. Together these numbers predict both addressed streams on the unspent copy through group 88. All 512 pairs agree, including 448 after the purchases. Those later comparisons use the actual payments. No additional purchases are counted there.

## A conditional bound on a thermal clock

This comparison tests a real-time thermal description, distinct from the [Euclidean reflection test](../../reflection/README.md). Suppose equal group durations $\delta$ and a finite Hamiltonian with dimensionless energies $E_m$ in units of Planck's constant divided by $\delta$. Let $U$ have phases $\exp(-2\pi iE_m)$ and $\rho$ have Gibbs weights $p_m\propto\exp(-\beta E_m)$ with $0<\beta<\infty$. For one Hermitian price observable $B$, **assume the ordered operator moments themselves** equal the measured products

$$
C(\ell)=\operatorname{tr}(\rho B U^{-\ell}B U^\ell)
       =\frac18\sum_{j=0}^7 b_j b_{j+\ell},\qquad 0\le\ell\le8.
$$

Here the later factors are checked against actual successive receipts on the unspent copy. The equality to operator products is an additional hypothesis. Symmetrized correlations alone would give a weaker test.

**A visible energy gap must reach at least $7/8$.** Each ordered pair contributes $p_m|B_{mn}|^2$ at frequency $E_n-E_m$. Since $C(8)=C(0)$, each nonzero contribution has gap in eighths. The first Fourier power $3-2\sqrt2$ is positive. The two frequency classes $1/8$ and $-1/8$ modulo one have equal weight because the correlation is real and even. An upward gap contributes strictly more than its reverse, by the Gibbs weights. Thus upward gaps must occur in **both** classes. The smallest positive gap in the second class is $7/8$. This is a gap bound, with no assertion about the mean energy of the purchases.

For equality take levels $0,1,\ldots,7$ divided by eight. In their Fourier basis of positions the step advances one position. Give $B$ the eight prices on its diagonal in that basis. Every energy eigenvector gives equal weight to the eight positions. All sampled observables commute, and every Gibbs temperature gives the same products. Raising the final level from $7/8$ to $15/8$ also leaves them unchanged. These controls exhibit the missing calibration even with two measured harmonics. The experiment establishes no equal elapsed times, thermal reference or identification of a bill with generator energy.

## Replay

Run **python3 -IBS read.py** here. The [integer checker](read.py) verifies the [original books](../../books.json.gz), [further bids](../../bids.json.gz), [repeated grants](../pulses.json.gz) and [second setting bids](../second_bids.json.gz) by digest. It checks both placements, all cyclic starts, actual later pairs, and both thermal controls level by level. All Fourier arithmetic uses $t^4=-1$. For the full payment replay see the [earlier checker](../work.py).
