# What one new answer costs after a long wait

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At 23 the twelve answers from update 25 through 36 are all different. A later answer differs from all twelve. A deadline on that new answer raises the minimum action for the initial twelve by at least a term **linear in the inverse deadline** for long waits. The same proof works for the earlier ten-answer test.

## Which observations enter

Use command one at first clearance, zero shift and route, thresholds 113 and 118. Give 21 and 38 equal grants of 40 or 60 each. Keep both receipt priorities separate. Test each preparation separately.

* For the [twelve readings](COMMON_WINDOW.md) use all 28 archived trials. At each amount and priority use the original purchase O, the five cuts adding one unit at 40 (E at 25 or 26, M at 27 or 28, L at 29), and X with one simultaneous extra unit at 10.
* For the [ten readings](REVISIT.md#signed-pair-with-one-extra-bit) use the 24 trials without X.

At the end of a completed nonempty update at 23, read the previous and current signed postings together with the parity of receipts from 40 since the purchase. The table needs only the initial window and the indicated later answer. The last two columns give enclosing **receipt** intervals on 19's own clock, from the [matched payments](COMMON_WINDOW.md#two-intervals-on-either-clock).

| $n$ | Initial ends at 23 | New answer at 23 | $V$ through initial window | $U$ through new answer |
|---:|---|---|---|---|
| 12 | 25–36 | 37 in O, L and ordinary M, 38 in E and reversed M, 39 in X | 5 to 10 | 5 to 11 |
| 10 | 23–32 | 33 | 2 to 10 | 2 to 10 |

Use one passive detector with certain answers on identical copies stopped separately at reproducible, strictly increasing dates on one undisturbed orbit. The detector receives no date, index or outside signal. Include timing, memory, power and all controls in the same time-independent generator $H\ge E_0 I$, with finite mean excitation $E=\langle H-E_0 I\rangle$. The books establish the labels and order. This instrument and its dates are hypotheses.

## Bound

Write $T$ for the span of the initial $n$ samples and $Y$ for the span from the same start through the new answer, in the generator's time units. Set

```math
 k=n-1,\qquad A_n=k^2/n,\qquad
 x=\frac{ET}{\pi\hbar},\qquad y=\frac{EY}{\pi\hbar},\qquad
 \delta=10^{-4},\qquad \kappa=\frac{32}{75\pi}.
```

Then

```math
 x>A_n+\min(\delta,\kappa x/y).
```

For twelve answers this gives **strictly more than $121/12+10^{-4}$ whenever $Y\le1358T$**. For ten, the [earlier bound](REVISIT.md#signed-pair-with-one-extra-bit) gives a larger margin at short waits. Both apply.

Suppose 19 can independently bound the two actions by $x\le ZV$ and $y\le ZU$, where $V,U$ are positive elapsed durations in the table. Then

```math
 Z>\frac{A_n+\min(\delta,\kappa V/U)}{V}.
```

Indeed divide by $x>0$ and use $1>A_n/x+\min(\delta/x,\kappa/y)$. A fixed conversion into 19's units with causal enclosures suffices if $Z$ bounds the converted excitation divided by $\pi\hbar$. The two action caps alone also suffice. They require independent evidence connecting the generator to a measured resource. Neither durations nor energy coverage follow from the books.

## Proof

Suppose $x\le A_n+\delta$, since higher costs already suffice. The [twelve-answer](../../phase_marks/TWELVE.md) and [ten-answer](../../phase_marks/TEN.md) results force all initial gaps equal to $\Delta=T/k$. Put $R=Y/\Delta=ky/x>k$ and $X=(H-E_0 I)\Delta/\hbar$. Use the spectral probability distribution of $X$ in the initial preparation. Different certain labels imply orthogonal supports. Use one purification with an idle reference for mixed preparations. Cancelling common evolution gives zeros of $\langle e^{ivX}\rangle$ at $v=1,\ldots,k$ and $v=R-j$ for $0\le j\le k$.

Let $L(z)=n^{-1}\sum_{j=0}^k e^{ijz}$ and set

```math
 B(z)=|L(z)|^2-\operatorname{Re}(e^{-iRz}L(z)).
```

The first term averages to $1/n$ by the integer zeros. The second averages to zero by the new answer. We will bound $\langle B(X)\rangle=1/n$ using the [clock remainder](NOISY_PAIRS.md#a-lower-bound-on-the-clock-remainder) $R_n(z)=z-P_n(z)$. The trigonometric polynomial $P_n$ has constant coefficient $\pi k/n$ and degree $k$, so

```math
 r=\langle R_n(X)\rangle=\frac{\pi}{k}(x-A_n)
 \le\frac{\pi\delta}{k}.
```

**Close to zero, $0\le z\le1/14$.** Here $B(z)\le Rz$ since $|L|\le1$ and $1-\cos((R-j)z)\le(R-j)z$. We claim $R_n(z)\ge b_n z$ with $b_{12}=8$ and $b_{10}=7$.

For $\theta_j=2\pi j/n$, the interpolation formula reads

```math
 R_n(z)=z-\sum_{j=0}^k\theta_j|L(z-\theta_j)|^2
             +\frac2n\sum_{j=1}^k\sin(jz).
```

The weights sum to one. Pair nodes $j,n-j$ for $1\le j<n/2$. The lower node has at least as much weight since both weights have numerator $1-\cos(nz)$ and $\cos(z-\theta_j)\ge\cos(z+\theta_j)$. Thus the weighted sum is at most $\pi(1-|L(z)|^2)$, including the middle node. Expanding the square and using $1-\cos u\le u^2/2$ gives $1-|L(z)|^2\le(n^2-1)z^2/12$. With $\sin u\ge u-u^3/6$ for $u\ge0$ we obtain

```math
 R_n(z)\ge z\left[1+k\left(1-\frac{k^2}{6\cdot14^2}\right)
              -\frac{\pi(n^2-1)}{12\cdot14}\right]\ge b_n z .
```

**Around the other nodes, $\pi/n\le z\le2\pi-\pi/n$.** The intermediate inequality in the [remainder proof](NOISY_PAIRS.md#a-lower-bound-on-the-clock-remainder) gives

```math
 R_n(z)\ge\frac{\pi(1-\cos(nz))}{3n^2}
 =\frac{2\pi}{3}\sin^2(z/2)|L(z)|^2\ge |L(z)|^2/30.
```

Here $\sin(z/2)\ge\sin(\pi/24)>0.13$. Thus $B(z)\le30 R_n(z)+|L(z)|$ in this region.

**Everywhere else on the positive half-line.** Distance to the nearest of the $n$ nodes, capped at $\pi/n$, is at least $1/14$. The global remainder bound gives $R_n(z)\ge2/(3\pi\cdot14^2)$. Use $B(z)\le2\le588\pi R_n(z)$.

Averaging these disjoint estimates and applying Cauchy–Schwarz to the middle region alone gives

```math
 \frac1n\le \max(R/b_n,588\pi)\,r+\sqrt{30r}.
```

For $n=12,10$ respectively, $\sqrt{30r}<q_n$ with $q_{12}=0.030$, $q_{10}=0.033$. In both cases $588\pi r+q_n<1/n$. Hence $Rr>b_n(1/n-q_n)\ge32/75$. Substituting for $r$ and $R$ proves the bound.

## A clock reaching the asymptotic coefficient

Use only these $n+1$ samples. Take the equal-amplitude [Fourier clock](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) of $n$ levels with step $\Delta$. Tensor it with a balanced two-level system of excitation gap $\pi\hbar/(R\Delta)$ for $R$ any positive multiple of $n$, and sum the generators. At steps zero through $k$ the Fourier factor gives orthogonality. At step $R$ that factor returns to the first ray and the second factor is orthogonal to its initial ray. A fixed measurement distinguishes the $n+1$ samples with the required labels. The mean cost satisfies $x-A_n=k/(2R)=x/(2y)$. Thus the inverse-wait order cannot be improved using these samples alone. The finite bound has a smaller coefficient. This construction supplies neither the intervening answers nor the service dynamics.

## Sharp leading coefficient for long waits

For the $n+1$ specified samples alone the sharp asymptotic lower coefficient is **one half**. More precisely, along every sequence of allowed instruments and dates with $Y/T\to\infty$,

```math
 \liminf \frac{Y}{T}(x-A_n)\ \ge\ \frac12.
```

To prove this, restrict to a subsequence on which the product remains bounded. Thus $x\to A_n$ and eventually all the first gaps agree. With the notation above $R\to\infty$ and $r\to0$. Choose $0<\eta<\pi/n$ and let $D$ denote $0\le X\le\eta$. The remainder bound implies

```math
 \left\langle |L(X)-\mathbf 1_D|\right\rangle\longrightarrow0 .
```

Indeed outside arbitrarily small fixed neighbourhoods of the nodes the probability tends to zero by the bound on squared capped distance. Inside them $L$ approaches one at zero and zero at every other node. This argument works for changing spectral laws. Since $\langle L(X)\rangle=1/n$ and $\langle e^{-iRX}L(X)\rangle=0$, the mass of $D$ tends to $1/n$ and $\langle e^{-iRX}\mathbf 1_D\rangle\to0$.

For $u\ge0$ use $u\ge(\pi/2)(1-\cos u)-\sin u$. The difference vanishes at zero and $\pi$. Its derivative on the first turn is $2\cos(u/2)(\cos(u/2)-(\pi/2)\sin(u/2))$, giving a maximum before $\pi$ and a minimum there. Each further turn adds $2\pi$. On $D$ take $u=RX$. Integrating gives $\liminf R\langle X\mathbf 1_D\rangle\ge\pi/(2n)$. By the interpolation formula $R_n'(0)=n$. For any fixed $\epsilon>0$ choose $\eta$ small enough that $R_n(z)\ge(n-\epsilon)z$ there. The remainder elsewhere is nonnegative. Thus $\liminf Rr\ge(n-\epsilon)\pi/(2n)$ for every such $\epsilon$. Take $\epsilon$ to zero and use $Rr=\pi(Y/T)(x-A_n)$.

The construction above attains one half along an unbounded sequence of waits. This establishes the leading lower coefficient across all deadlines. It does not fix the optimum at each prescribed wait.

Run `python3 -IBS linear_wait.py` here for the [rational constants](linear_wait.py), and `python3 -IBS common_window.py` and `python3 -IBS revisit.py` for the two record checks.
