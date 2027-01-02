# Eleven and twelve different answers without a regular clock

**2a · Conditional theorem.** Under [the same passive detector hypotheses](EIGHT.md#assumptions-and-sharp-constants), take $n=11$ or $12$ certain, pairwise distinct answers. Let $E$ be the mean excitation of the whole autonomous instrument, including control and timing. Let $T$ be the span of the $n$ dates on its calibrated clock. The sharp minimum is

```math
 \frac{ET}{\pi\hbar}\ge\frac{(n-1)^2}{n}.
```

**Any unequal spacing adds more than 0.0001 in these units.** This margin is a lower bound for perfect discrimination. The [twelve readings at 23](../thermal/shells/COMMON_WINDOW.md) use this result with no clock assigned to individual postings within one update.

## Extending the ten-answer proof

Use [the partition argument](TEN.md#reducing-the-possibilities) and the same units of $\pi\hbar/E$. Equal gaps have the stated sharp minimum and equality spectrum by [Fourier interpolation](PERIOD.md#a-finite-word-fixes-three-minima). For unequal gaps let $k=n-1$ and suppose their sum is at most $B=k^2/(k+1)+0.0001$. The outer two gaps on each end must agree within their pair since $2+(k-2)^2/(k-1)>B$, using the eight- and nine-gap results of [TEN](TEN.md). Enumerate the nonconstant partitions of the remaining $k-2$ places after collapsing each pair. Restore the pairs and choose a shortest letter of length $l$.

The [exact replay](twelve.py) uses all four earlier ratio certificates and six more. The table uses the notation of [the sector proof](TEN.md#proof-of-the-four-implications). The base length $x$ need not be the shortest. The first coordinate of the sector is $\pi x X$, where $X$ is the nonnegative spectral variable with mean one. Require a run of at least $m$ copies of $x$, and an occurrence of a different length $y$ immediately surrounded by at least $s$ copies of $x$ in total on its two sides. The implication is $a\le y/x\le b\Rightarrow x>c$.

| $m$ | $s$ | $a$ | $b$ | $c$ | Rounded minimum exceeds | Curvature below |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 1.42 | 2.02 | 0.818 | 2.584 | 40 |
| 3 | 3 | 1.28 | 1.50 | 0.875 | 2.811 | 29 |
| 3 | 3 | 1.36 | 1.71 | 0.832 | 2.666 | 29 |
| 3 | 4 | 1.27 | 1.58 | 0.871 | 2.776 | 38 |
| 3 | 6 | 1.28 | 1.86 | 0.860 | 2.746 | 63 |
| 5 | 9 | 1.21 | 1.84 | 0.900 | 2.860 | 114 |

Use the integer coefficient lists `EXTRA` of the replay in the same order. Beyond first coordinate 11 the value is above $22c/7$ by subtracting the absolute coefficient sum in each row. For the rest use the 62,481 vertices $(i,j)/32$ with $0\le j\le i\le352$. Evaluate each sine and cosine at half the argument by [the earlier evaluator](ten.py) on the grid of denominator 64000. The input to that evaluator is at most $11\cdot11/2<92$. Double the angle and round down to multiples of $10^{-12}$. Errors below $2\cdot10^{-12}$ at half angles give errors below $10^{-11}$ after doubling. Angle addition then costs less than $5\cdot10^{-11}$ in absolute error per sine or cosine. The absolute coefficient sum is below ten, so the total error is below $500\cdot10^{-12}$. In each row the displayed minimum less this error and the **row's** curvature divided by $8\cdot32^2$ exceeds $22c/7$. The same interpolation and zero-moment proof therefore applies.

## Excluding every partition

For an interval $u\le l\le v$ start with the [single-length estimates and adjacent-pair tiling](TEN.md#checking-every-placement), now using all ten sectors with $x=l$. Let $d_h$ be the single-place lower bound and $n_h$ the multiplicity for each letter $h$. Set $R=B-\sum_h n_h d_h$. Use two further checks if the tiling has not excluded the interval.

1. For different lengths $x,y$ both occurring in runs of at least two, either $x+y>2$ by the [two doubles lemma](../thermal/shells/EIGHT_DATES.md#two-unequal-lengths-with-both-doubles) or the larger exceeds $11/9$ times the smaller. Thus each disjoint pair costs at least $\min(2,20u/9)$. If $\min(n_x,n_y)(\min(2,20u/9)-d_x-d_y)>R$ the interval is excluded.
2. Any base length $x$ is at most $q=d_x+R/n_x$. For a sector with sufficient run and adjoining counts, suppose $q\le c$ and $a q\le\max(d_y,2-q)$. The adjacent unequal pair bound gives $y\ge ax$. Hence $y>bx$. If $n_y(bd_x-d_y)>R$ this too is impossible.

Scale all lengths by $10^7$. Round $B$ and upper endpoints up, lower estimates down. In the second test use the upper rounding for $q$ in both comparisons. No gap is assumed to be a grid multiple. Bisect unresolved **closed intervals** at an integer interior point. The replay fails if none remains. It excludes all cases with the following counts.

| Readings | Nonconstant partitions | Choices of a shortest letter | Final intervals |
|---:|---:|---:|---:|
| 11 | 4,139 | 17,006 | 17,566 |
| 12 | 21,146 | 94,827 | 99,569 |

Run `python3 -IBS twelve.py` here. The replay checks all ten sectors and the two interval counts. This proves the two finite cases. The [general minimum](MANY.md) remains open.
