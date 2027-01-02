# What does it cost to give the two answers?

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · 19 and 40 on opening 1486.** The [two diagnostic gates](CONTRAST_SWITCH.md) use a different separation on each of three preparations. Suppose one passive clock with the same initial preparation and fixed detector at a station must reproduce those sharp answers. How much energy width D does the clock need? The answer depends on **when the copies start**. It also predicts a second, reserved fringe without staggered gates.

| Clock starts | Least $D h/\hbar$ | An attaining number of energies |
|---|---:|---:|
| Fresh at each pair's first gate | $3\pi/17$ | 4 |
| Common elapsed origin at clearance | $9\pi/17$ | 10 |

Here $h=3(p+q)$ in proper time units. Use either price pair from [the gate test](CONTRAST_SWITCH.md) consistently on all three trials. Assume the same generator H and occupied energy weights throughout. The detector may differ by station. Use copies stopped separately. Require **only** the designated two answers per setting. A clock supplying [the full record](DARK_HOLDS.md) faces additional constraints.

[Receipt and mark replay](contrast_switch.py) · [Exact identities and error calculation](four_levels.py)

## Fresh copies

Measure phases $\theta=(E-E_0)h/\hbar$ from the midpoint of the occupied energy interval. Write $C_t$ for the mean of $\exp(-it\theta)$ over those energy weights. This is the overlap at duration th up to a phase. For $d=48,51,54$ the two diagnostic stops are separated by $16h,17h,18h$. The opposite sharp answers therefore require

```math
C_{16}=C_{17}=C_{18}=0 .
```

There must be at least four distinct phases modulo a full turn. For at most three, absorb the sixteenth power into each weight. The successive powers starting at zero form an invertible Vandermonde matrix on the distinct points, forcing all weights to vanish.

Put $\alpha=\pi/34$. On $|\theta|\le3\alpha$ the function

```math
F(\theta)=(\cos\theta-\cos\alpha)\cos(17\theta)
```

is nonnegative and vanishes only at $\pm\alpha,\pm3\alpha$. Its mean is zero by the three overlaps and the cosine product identity. Thus if the width is at most $6\alpha$ in phase units all weight must be on those four points. The count just proved excludes any smaller width.

Give equal weights within each opposite pair, with total pair weights proportional to $\sin(3\alpha)$ at the inner pair and $\sin\alpha$ at the outer pair. At 16 the cosines are $\sin\alpha$ and $-\sin(3\alpha)$. At 18 both signs reverse. At 17 both vanish. Prepare a pure superposition with those probabilities. Projecting onto that input distinguishes the initial clock from every later stop. Label the initial outcome zero at 19 and one at 40. This proves attainment with one test per station.

## Copies started at clearance

Now the dates $pi+qm_i$ must use **one origin per station across all three settings**. The same input and test must work even when the two stops compared come from different settings. The first group of three vectors has one answer and the second group the other. Every cross pair must be orthogonal. At 19 the time from the first gate in a trial with difference d to the diagnostic gate in one with difference $d'$ is $pd'+qd$. At 40 it is $pd+qd'$. In units of h the nine required zeros are

```math
17,\quad 17\pm s,\qquad s\in S=\left\lbrace 1,\frac{p}{p+q},\frac{q}{p+q},\frac{p-q}{p+q}\right\rbrace .
```

These four positive frequencies are distinct for both price pairs. Take a nonzero linear combination G of 1 and the four functions $\cos(s\theta)$ that vanishes at $\alpha,3\alpha,5\alpha,7\alpha$. There are five coefficients and four constraints. Independence follows from the first five even derivatives at zero by Vandermonde.

**Why its sign alternates.** On $(0,9\alpha]$ a nonzero sum of n cosines with distinct frequencies between zero and one has at most $n-1$ zeros including multiplicities. For one term the cosine is positive. To remove a frequency r set $f=\cos(r\theta)\gt 0$. If the sum G has k positive zeros, $(G/f)'$ has at least $k-1$ there and also vanishes at zero. Rolle's theorem gives at least $k-1$ positive zeros for

```math
(f^2(G/f)')'=f(G''+r^2G).
```

The right side divided by f has one fewer term. This proves the count by induction. Thus G has exactly the four specified positive zeros, all simple.

Choose the sign so $G(\theta)\cos(17\theta)$ is nonnegative on $[-9\alpha,9\alpha]$. By the nine overlaps its mean is zero. Its positive zeros are precisely the five odd multiples through $9\alpha$. Any mass at zero is excluded by the real part of $C_{17}$, since all the other allowed points have zero cosine there.

A smaller width would leave only the first four opposite pairs. Denote their total weights by $w_j$ for $j=0,\ldots,3$. At the four arguments $17+s$ the real parts require

```math
\sum_{j=0}^3(-1)^j w_j\sin((2j+1)\alpha s)=0 .
```

Divide by $\sin(\alpha s)$. Each quotient equals $1+2\sum_{k=1}^j\cos(2k\alpha s)$, a polynomial of degree j in $\cos(2\alpha s)$. A polynomial of degree at most three with four distinct roots is zero. Comparing leading coefficients successively forces every weight to vanish.

The following overlap attains width $18\alpha$.

```math
C_t=\cos(\alpha t)\prod_{s\in S} \frac{\cos(2\alpha t)+\cos(2\alpha s)}{1+\cos(2\alpha s)} .
```

Each factor is a normalized positive mixture of phase exponentials. The product has positive weights at all ten odd multiples from $-9\alpha$ to $9\alpha$ and vanishes at the nine required arguments. Use a pure input with these weights and project onto the span of the first three clock vectors at that station. Orthogonality gives both sets of answers. The construction proves a minimum width. We have not minimized dimension without a width constraint in this second case.

## A second prediction at the middle setting

Use $R=147$ and expose both arms for 78 complete periods of their respective clocks, from the last receipt of purchase 1 to the last of 79. Calibrate matched stationary windows and use the same path and reference controls as [before](CONTRAST_SWITCH.md). Under prices 79 and 77 the difference is $17h$, giving zero contrast at every allowed width. Under 20 and 19 it is $34h$. **At either minimum width** all occupied phases are odd multiples of $\alpha$, so $C_{34}=-1$ after centering. Full contrast returns. Width saturation is essential to that prediction. The [staggered experiment](CONTRAST_SWITCH.md) needs no saturation.

## Error control near the first minimum

Suppose the three overlaps at 16, 17 and 18 have magnitudes at most $\eta$ including stop errors, and $|\theta|\le3\alpha+\delta$. On the inner interval $\cos^2(17\theta)\le289 F(\theta)$. Indeed $T_{17}(\cos\theta)=\cos(17\theta)$ vanishes at input $\cos\alpha$ and its derivative has magnitude at most 289 by $|\sin(17\theta)|\le17|\sin\theta|$ and continuity. The two factors in F have the same sign there.

Take $\eta=\delta=10^{-4}$. On the tails $|\cos(17\theta)|\le17\delta$ and $|\cos\theta-\cos\alpha|\lt 1/25$. The overall mean of F has magnitude at most $2\eta$. Therefore

```math
\mathbb E\cos^2(17\theta)\le289(2\eta+17\delta/25)+(17\delta)^2<0.078 .
```

Since $\operatorname{Re} C_{34}=2\mathbb E\cos^2(17\theta)-1$, the squared contrast exceeds **0.71** at the exact hold before instrumental errors. Here $\eta$ bounds amplitude. Using binary errors alone would require error probabilities of order $2.5\times10^{-9}$ or smaller. No such precision has been demonstrated on these records.
