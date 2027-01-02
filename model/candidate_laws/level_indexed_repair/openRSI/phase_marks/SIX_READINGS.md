# What do four, five or six distinct readings cost?

**2a · Conditional clock theorem.** An observer uses the same detector on copies stopped at different dates. Each stopping date gives a different certain answer. With four, five or six dates, the least possible mean excitation times elapsed duration requires **equally spaced readings**. The observer need only time the span from the first reading to the last to apply the lower bound.

## The sharp bound

Take $n\in\lbrace 4,5,6\rbrace$ and dates $t_1<\cdots<t_n$ on one calibrated clock. Put $T=t_n-t_1$. Use one time-independent Hamiltonian $H$ bounded below by $E_0$ and finite mean excitation $E=\langle H-E_0\rangle$. Use the same time units for the generator and the duration. Include all memory, timing, power and control resources used to generate the answers. Each copy follows the same undisturbed evolution up to its reproducible stopping date. The fixed passive detector receives no index, date or other side information.

If the $n$ answers are certain and pairwise distinct, then

```math
 \boxed{\displaystyle \frac{ET}{\pi\hbar}\ge\frac{(n-1)^2}{n}.}
```

| Readings | Gaps | Minimum $ET/(\pi\hbar)$ |
|---:|---:|---:|
| 4 | 3 | $9/4$ |
| 5 | 4 | $16/5$ |
| 6 | 5 | $25/6$ |

Any unequal spacing gives a strict inequality. Equal spacing admits equality. In particular six readings here span **five** gaps. The [six-gap test](SIX_GAPS.md) has seven dates and allows the two ends to give the same answer.

## What the readings imply

Distinct certain answers have orthogonal supports. Otherwise the effect for one answer could not be identity on one support and zero on the other. Orthogonality implies $E>0$ since a preparation at the lower bound is stationary. Use the initial spectral probability law of $X=(H-E_0)/E$, with $X\ge0$ and $\langle X\rangle=1$. Measure gaps in units $\hbar/E$. The function

```math
 F(v)=\langle e^{ivX}\rangle
```

vanishes at every sum of consecutive gaps. Indeed the two translates at the ends are orthogonal and the common earlier evolution cancels. The same argument works for a mixed preparation by purification with an idle reference.

We use three previous bounds, in these units.

1. A run of $k$ equal gaps $l$ gives $F(l)=\cdots=F(kl)=0$, hence $l\ge k\pi/(k+1)$ by the [equally spaced clock bound](PERIOD.md#a-finite-word-fixes-three-minima). In particular each gap is at least $\pi/2$.
2. Two different gaps anywhere have sum greater than $16/3$ by the [two-zero bound](QUARTERS.md#two-distinct-zeros).
3. Different adjacent gaps have sum greater than $2\pi$ since their sum also gives a zero. This is the [unequal split bound](SIX_GAPS.md#three-zeros-from-an-unequal-split).

For equal spacing the first bound with $k=n-1$ gives the claimed cost. For attainment put $\Delta=T/(n-1)$ and use an equal-amplitude superposition of $n$ levels of excitation $2\pi\hbar j/(n\Delta)$ for $0\le j<n$, starting at the first date. The $n$ successive translates form an orthonormal Fourier basis by summing roots of unity. Measure in this basis. The mean excitation is $\pi\hbar(n-1)/(n\Delta)$ as required.

## Unequal spacings

Let $l$ be the shortest gap, $j$ its multiplicity and $h$ the next distinct length. There is an adjacent pair consisting of a shortest gap and a longer one.

**Three gaps.** This pair and the remaining gap cost more than $2\pi+\pi/2>9\pi/4$.

**Four gaps.** If $j\le2$, their sum is at least $2(l+h)>32/3>16\pi/5$. If $j=3$, two shortest gaps are consecutive, so $l\ge2\pi/3$. The unequal adjacent pair and the two remaining gaps cost more than $2\pi+4\pi/3>16\pi/5$.

**Five gaps.**

* If $j\le2$, the sum is at least $2(l+h)+h>40/3$, since $h>8/3$.
* If $j=3$, take the unequal adjacent pair above. Among the three remaining gaps are two shortest and one longer. Their cost together with the pair exceeds $2\pi+16/3+\pi/2$.
* If $j=4$ and the longer gap is away from the centre, there is a run of at least three shortest gaps. Thus $l\ge3\pi/4$ and the cost exceeds $2\pi+9\pi/4$.

Each of these totals exceeds $25\pi/6$. The remaining pattern is $l,l,h,l,l$.

## One longer gap in the middle

Suppose $4l+h\le25\pi/6$. We have $l\ge2\pi/3$ and $l+h>2\pi$, so

```math
 l<\frac{13\pi}{18},\qquad \frac{23}{13}<\frac{h}{l}\le\frac94 .
```

The five gaps give zeros at $l,2l,h+l,h+2l,h+3l$. We use only those five. Put $x=lX$, $y=(h-2l)X$, so $x\ge0$ and $|y|\le x/4$. Define

```math
 D(x,y)=x+1.17\cos x+1.34\sin x+0.61\cos(2x)+0.17\sin(2x)
 +0.26\cos(3x+y)+0.15\cos(4x+y)+0.12\cos(5x+y).
```

All decimals are exact. The spectral average of $D$ is $l$ since every trigonometric term has zero average. The following certificate gives $D>2.28$ everywhere in this sector. This contradicts $l<13\pi/18$ and completes the proof.

### Finite certificate

For $x\ge6$ the first two sine and cosine pairs have amplitudes below $1.8$ and $0.65$, and the last three terms have total absolute value at most $0.53$. This suffices.

For $0\le x\le6$ take all 3,721 vertices $(i/10,j/40)$ for $0\le i\le60$ and $-i\le j\le i$. The [integer replay](six_readings.py) uses the Taylor polynomials of sine and cosine through degree 128 at each argument. The largest argument is $31.5$, so each absolute remainder is bounded by $32^{129}/129!<10^{-15}$. Multiplication by $100\cdot40^{128}\cdot128!$ clears all denominators. The least polynomial value for D occurs at $(i,j)=(36,-36)$ and exceeds $2.3005$. The sum of absolute trigonometric coefficients is $3.82$, so the total error is below $4\cdot10^{-15}$.

Split each rectangular grid cell into triangles. Both sloping edges of the sector follow cell diagonals. Every triangle has coordinate widths at most $1/10$ and $1/40$. Termwise differentiation gives

```math
 |D_{xx}|\le13.37,\qquad |D_{xy}|\le1.98,\qquad |D_{yy}|\le0.53 .
```

At any point of a triangle take barycentric weights on its vertices. Taylor expansion about the point cancels the weighted linear terms. Each coordinate variance is at most a quarter of its squared width, by measuring from the midpoint of its range. The mean absolute cross term is at most the geometric mean of the variances. Hence the difference from linear interpolation is less than

```math
 \frac{14+2\cdot 2/4+1/16}{800}<0.019.
```

This leaves $D>2.28$ including the boundaries.

## Checks and scope

Run `python3 -IBS six_readings.py` here for the middle-gap certificate, the case arithmetic and the costs of the attaining clocks. The [earlier replay](six_gaps.py) checks the two unequal-gap lemmas. A physical application must establish the five or fewer gaps on the same preparation and identify what distinguishes every pair of readings. Posting order alone gives no elapsed duration. Timing jitter, errors in the answers and external drives require separate bounds.
