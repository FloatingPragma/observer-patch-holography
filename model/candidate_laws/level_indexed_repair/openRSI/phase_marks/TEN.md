# Nine and ten certain answers at arbitrary dates

**2a · Sharp cost for a fixed autonomous detector.** Use [the eight-reading assumptions](EIGHT.md#assumptions-and-sharp-constants). The clock can have arbitrary strictly increasing sample dates on the reproducible evolution. Use separate stopped copies. Count all memory, timing, control and power in the common generator, with no side information to the passive detector. For $n\in\lbrace 9,10\rbrace$ pairwise distinct certain answers, duration $T$ between first and last, mean excitation $E$ above a lower bound and $k=n-1$,

```math
 \frac{ET}{\pi\hbar}\ge\frac{k^2}{k+1}.
```

This note proves the next two cases. Only the minima are sharp. The positive margins require perfect discrimination.

| Readings | Minimum | If the gaps differ |
|---:|---:|---:|
| 9 | $64/9$ | $>64/9+0.001$ |
| 10 | $81/10$ | $>8.101$ |

The ten-answer case applies to [completed transactions at 23](../thermal/shells/COMMITTED.md). The [return test](../thermal/shells/REVISIT.md) uses a subsequent reading of the very same pair. For an arbitrary count see [the general estimates](MANY.md).

## Reducing the possibilities

Use the [spectral reduction](EIGHT.md#from-recorded-answers-to-gaps) with nonnegative normalized excitation $X$, $\langle X\rangle=1$ and $F(v)=\langle e^{ivX}\rangle$. Here lengths are in units of **$\pi\hbar/E$**, so every consecutive sum $z$ gives $F(\pi z)=0$. For constant gaps, [the finite clock inequality](PERIOD.md#a-finite-word-fixes-three-minima) and its Fourier construction give the claimed minimum and the equality spectrum.

For unequal gaps suppose the total is at most $B=k^2/(k+1)+0.001$. Different adjacent lengths sum to more than 2 by [the three-zero bound](SIX_GAPS.md#three-zeros-from-an-unequal-split). Thus the first two lengths agree and the last two agree. Otherwise the remaining $k-2$ consecutive gaps give a total for the whole list exceeding $2+(k-2)^2/(k-1)>B$ by [the earlier bounds](EIGHT.md).

Identify positions with identical lengths by the same letter. Collapse each of the two end pairs to one place for enumeration. Keep every nonconstant partition of the resulting $k-2$ places. Restore the pairs and try each letter as the shortest length $l$. Let $m$ be its longest run. For another letter of length $h$, let $r$ be its own longest run. Define $s$ as the greatest total number of consecutive shortest gaps immediately on the left and right of any one occurrence of $h$. Thus $F$ vanishes at $\pi(h+jl)$ for $0\le j\le s$.

The following bounds suffice.

* A run of $r$ gives $h\ge r/(r+1)$, and likewise $m/(m+1)\le l\le B/k$.
* Always $h\ge l$ and $h+l>56/33$ by [two different zeros](QUARTERS.md#two-distinct-zeros) and $\pi<22/7$. If $s>0$ use $h+l>2$ instead.
* When $m,r\ge2$, $h\ge\min(2-l,11l/9)$. Indeed if $h/l\le11/9$, the [two doubles lemma](../thermal/shells/EIGHT_DATES.md#two-unequal-lengths-with-both-doubles) gives $h+l>2$.
* Use the four implications below. Each row applies when both counts are at least their tabulated values. It gives $l>c$ if $a\le h/l\le b$.

| Required $m$ | Required $s$ | $a$ | $b$ | $c$ |
|---:|---:|---:|---:|---:|
| 2 | 3 | 1.6 | 2.2 | 0.720 |
| 2 | 4 | 1.5 | 2.4 | 0.780 |
| 3 | 3 | 1.425 | 1.91 | 0.821 |
| 4 | 7 | 1.28 | 2.13 | 0.872 |

## Checking every placement

The [integer and rational replay](ten.py) enumerates partitions in order of first appearance of each letter. On an interval $u\le l\le v$ start each other length at the largest applicable lower bound above, using $u$ in increasing and $v$ in decreasing terms. In particular the third bound contributes $\min(2-v,11u/9)$. For each applicable table row, if $v\le c$ and the bound so far is at least $av$, then $h/l>b$. Raise the bound to at least $bu$.

Tile the list by single places at their lower bounds and adjacent unequal pairs at cost 2. To maximize the resulting lower bound on a prefix, either add the last place to the preceding prefix, or the last pair if eligible to the prefix two places back. Stop if the result for the whole list exceeds $B$. Otherwise bisect the interval for $l$ and check both halves. The checker fails on an unresolved interval at depth 16.

| Gaps | Nonconstant partitions | Choices including shortest letter | Final subintervals, all excluded |
|---:|---:|---:|---:|
| 8 | 202 | 673 | 739 |
| 9 | 876 | 3262 | 3568 |

No discretization of the actual lengths is needed. Each subinterval is checked including both endpoints.

## Proof of the four implications

Here $m,s$ denote the two **required** counts. Set $x=\pi l X$, $y=x(h/l-a)/(b-a)$, so $0\le y\le x$. Use angles $w_i$ in the following order,

```math
 x,2x,\ldots,mx,\qquad (a+j)x+(b-a)y\quad(0\le j\le s).
```

For each row use the two integer coefficient vectors $C,S$ printed in `SECTORS` in [ten.py](ten.py), in that order of angles. Define

```math
 D=x+10^{-4}\sum_i(C_i\cos w_i+S_i\sin w_i).
```

All trigonometric terms have zero mean by the run and the adjoining sums. Therefore $\langle D\rangle=\pi l$. We check $D>22c/7$.

For $x\ge10$ the absolute coefficient sum after scaling is below 7. For the rest take all 205,761 vertices $(i,j)/64$, $0\le j\le i\le640$, cutting each square along its rising diagonal. At each vertex evaluate the two parts of a shifted angle separately and use angle addition. Every input angle is at most 92 and an integer multiple of $1/64000$. Use Taylor polynomials through degree 320 with common denominator $64000^{320}320!$ and round down to multiples of $10^{-12}$. Each input error is below $2\cdot10^{-12}$ since $92^{321}/321!<10^{-12}$. The sum of the two product errors for a shifted angle is below $10^{-11}$. The error in $D$ is below $70\cdot10^{-12}$.

The four least rounded values exceed 2.477, 2.495, 2.602 and 2.758 respectively. For an angle $w_i=p_i x+q_i y$, its range on any triangle is at most $(p_i+q_i)/64$. The replay checks

```math
 10^{-4}\sum_i(|C_i|+|S_i|)(p_i+q_i)^2<80.
```

As in [the earlier interpolation proof](EIGHT.md#certificate-for-the-last-inequality), the linear error cancels at a barycentric average, and the variance is at most a quarter of the squared range. The interpolation loss is below $80/(8\cdot64^2)$. Subtracting both errors leaves more than $22c/7$ in every row. This proves the four implications and completes the exclusion.

Run `python3 -IBS ten.py` here. The replay checks the four sectors and every interval bound. Earlier inequalities have separate replays in their linked proofs.
