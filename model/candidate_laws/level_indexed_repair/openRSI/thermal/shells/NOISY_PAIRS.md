# How often may the clock at 23 give the wrong pair?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 23 gives eight different answers when asked for the last two signed postings. Suppose the last two stops each add one more clock step. Even allowing an average error probability of **one in a thousand** on the uniform schedule, the eight answers exclude the least expensive clock for the first six. On the schedule with a skipped step, **one in two thousand** suffices. An independent upper limit on the wait for the final two answers also gives a test without knowing their exact dates.

[Eight pairs and the two schedules](NEXT_PAIR.md) · [Native books](warning.json.gz) · [Delay comparison](TRIADS.md#a-quantum-reading-on-the-same-interval) · [Replay](noisy_pairs.py)

## The observer test

After clearance use command 1, buying equal amounts at 21 and 38, from 40 units each in multiples of 20. Keep the two priorities separate. On independently stopped copies read postings 33 through 40 at 23. Each answer is the ordered pair of previous and current signed peer. The [eight recorded pairs](NEXT_PAIR.md#what-23-records) are distinct within each priority. The same fixed detector must answer on all copies. It receives no outside date, index or other instruction distinguishing the stops.

Assume one autonomous evolution up to each reproducible stopping date, including all timing, signals, control, memory and power used to give the answers. Let $E$ be its finite mean excitation above a lower bound $E_0$ of the generator $H$. Use energy units conjugate to the chosen clock after fixed affine conversions. Let $e$ bound the **average** of the eight error probabilities with equal weights. A bound at every stop suffices. This is a probability test. A single observed list does not estimate the error of a proposed instrument.

Write $\Delta$ for the step and set $X=(H-E_0)\Delta/\hbar$, $\mu=\langle X\rangle$. The first six dates in steps from posting 33 are $0,1,2,3,4,p-1$. Both $p=6$ and $p=7$ are tested. These are hypotheses on the dates even when the answers have errors. The [three delay widths](NEXT_PAIR.md#the-prediction-from-the-first-six) sum to $S\ge T=(p-1)\Delta$. Hence $ES/\hbar\ge(p-1)\mu$. The earlier exact six-answer budget is $ES/\hbar=\pi(p-1)^2/p$. To reject that budget it suffices to prove $\mu>\pi(1-1/p)$.

| $p$ | All eight dates with two further steps | Earlier $ES/(\pi\hbar)$ | Excluded if $e$ is at most | A clock fits that budget with $e$ below |
|---|---|---:|---:|---:|
| 6 | 0, 1, 2, 3, 4, 5, 6, 7 | $25/6$ | 0.001 | 0.001347 |
| 7 | 0, 1, 2, 3, 4, 6, 7, 8 | $36/7$ | 0.0005 | 0.000772 |

The last column uses $S=T$ as in the [date assignments](NEXT_PAIR.md#what-replaces-the-minimum). The two numerical columns bracket the error threshold. Below we give an exact finite optimization for the intervening range, the sharp leading change at small error, and a closed solution under an additional period assumption.

## From eight probabilities to a lower bound

For the two extra unit gaps let $n=p+2$. For the first six dates alone use $n=p$. In each case the set of dates $I$ has every positive integer difference $k<n$. Let $m_k$ count pairs with that difference. Put

```math
 a_k=-\frac{2\pi(n-k)}{n^2},\qquad b_k=-\frac2n+a_k\cot(\pi k/n),\qquad
 L^2=\sum_{k=1}^{n-1}\frac{a_k^2+b_k^2}{2m_k}.
```

Use the [clock minorant](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima), a trigonometric polynomial below $x$ on $x\ge0$,

```math
 P_n(x)=\pi(1-1/n)+\sum_{k=1}^{n-1}(a_k\cos kx+b_k\sin kx).
```

It matches $x$ at $2\pi j/n$ for $0\le j<n$ and has derivative one at the nonzero nodes. The formula is derived below. Write $R_n=x-P_n$. Then

```math
 \boxed{\displaystyle \mu\ge\pi(1-1/n)-L\big(2\sqrt{8e}+8e\big)+\langle R_n(X)\rangle .}
```

To prove this, purify the preparation with an idle reference and let $G$ be the Gram matrix of the translates $\psi_j=e^{-\mathrm i jX}\psi$ at $j\in I$. Form the Hermitian matrix $W$ with zero diagonal and entry $W_{ji}=(a_k+\mathrm i b_k)/(2m_k)$ when $j-i=k>0$. Then $\langle P_n(X)\rangle=\pi(1-1/n)+\operatorname{Tr}(WG)$ and the Frobenius norm of $W$ is $L$.

Represent the detector by orthogonal outcome projections in a larger space. Explicitly the common isometry for effects $M_j$ sends a vector $v$ to the list of vectors $\sqrt{M_j}v$, including any failure outcome. This preserves G. Split each column into its projection on the correct outcome and its remainder. Write the resulting matrices as $A,B$. Then

```math
 G=(A+B)^*(A+B),\qquad A^*A\ \text{diagonal},\qquad
 \lVert A\rVert_{\rm op}\le1,\qquad \lVert B\rVert_F^2\le8e .
```

Even on the first six columns alone the total error is at most $8e$. The trace against $A^*A$ vanishes. Each cross term is bounded by $L\lVert B\rVert_F$ by Cauchy–Schwarz, and the last term by $L\lVert B\rVert_F^2$. This gives the bound. For $n=8,9$ the [rational check](noisy_pairs.py) gives $L<0.698,0.758$ respectively. Dropping the nonnegative remainder proves the two exclusions in the table.

## When only the latest date is bounded

Keep the six initial dates. Suppose both extra stops occur later and the last is at most $M$ steps from posting 33. They may be at noninteger steps. Put $K=\max(M/2,2p/\pi)$ and $[z]_+=\max(z,0)$. In the bound above take $n=p$ with $L<0.813,0.901$ respectively. We can retain

```math
 \langle R_p(X)\rangle\ge
 \frac{2}{3\pi}\,
 \frac{\left[\sqrt{[8-p-8e]_+}-\sqrt{8e}\right]_+^2}{8K^2}.
```

For example, with $M=10$ and $e\le10^{-8}$ this proves $\mu-\pi(1-1/p)>0.0016$ for $p=6$ and $>0.0005$ for $p=7$. A bound on just the time after posting 38 gives M by adding $p-1$ steps. The improvement can shrink as the allowed wait grows, as it must by the [arbitrary wait control](NEXT_PAIR.md#what-replaces-the-minimum).

**Proof.** Let $d(x)$ be the distance to the nearest of the $p$ nodes $2\pi j/p$, capped at $\pi/p$. We prove below that $R_p(x)\ge 2d(x)^2/(3\pi)$. Recenter all eight translates at step $M/2$ by a common unitary. Round X to its nearest node by spectral calculus. For the original step numbers $s_j$, detector isometry $V$, initial purification $\psi$ and rounded generator $\widehat X$, use $C_j=V e^{-iMX/2} e^{-i(s_j-M/2)\widehat X}\psi$ in the same frame as $A+B$. The resulting eight columns form a matrix C of rank at most p, since the rounded generator has at most p phases. For any recentered date s the spectral phase error in modulus is at most $K d(x)$. Use $|s|\le M/2$ until the distance cap is reached and the bound 2 afterwards. Thus

```math
 \lVert A+B-C\rVert_F^2\le8K^2\langle d(X)^2\rangle .
```

On the other hand $\lVert A-C\rVert_F^2\ge8-8e-p$. Indeed A has squared norm at least $8-8e$ and its projection onto the column space of C has squared Frobenius norm at most p since $\lVert A\rVert_{\rm op}\le1$. The triangle inequality proves the claim.

### A lower bound on the clock remainder

For general n write $\theta_j=2\pi j/n$ and $u_j=x-\theta_j$ for $0\le j<n$. An interpolation formula, using continuous limits at the nodes, is

```math
 P_n(x)=\frac{1-\cos(nx)}{n^2}
 \left(\sum_j\frac{\theta_j}{1-\cos u_j}
       +\sum_j\cot(u_j/2)-n\cot(x/2)\right).
```

The weights on the $\theta_j$ are squared moduli of $n^{-1}\sum_{k=0}^{n-1}e^{\mathrm i k u_j}$. They sum to one, select their own node there and have zero derivative there. Their weighted sum has the cosine coefficients above and sine coefficients $a_k\cot(\pi k/n)$ by the finite geometric sum and its derivative. The cotangent terms together give $-(2/n)\sum_{k=1}^{n-1}\sin(kx)$, using $\sum_j\cot(u_j/2)=n\cot(nx/2)$ from the sine product. This supplies the required derivatives and proves the formula.

For $0<x<2\pi$ away from the nodes, put $g(u)=(u-\sin u)/(1-\cos u)$, extended at zero. Since $-u\cot(u/2)$ is a primitive,

```math
 \frac{n^2 R_n(x)}{1-\cos(nx)}
 =\sum_j g(u_j)-\frac{n}{2\pi}\int_{x-2\pi}^x g(u)\,du .
```

This is the sum of the excesses of right endpoint values over interval averages on n equal intervals. On $|u|<2\pi$, $g'(u)\ge1/3$. For $v=|u|/2$ this reduces to $\sin v-v\cos v\ge\sin^3 v/3$, by differentiating both sides from zero and using $v\ge\sin v\cos v$. Hence the sum is at least $\pi/3$.

Up to $x=2\pi-\pi/n$, $1-\cos(nx)\ge 2n^2 d(x)^2/\pi^2$, using the distance to the nodes for this n. From there to $2\pi$ the distance is capped and $R_n$ increases. Indeed the derivative zeros at the nonzero nodes and one between each successive pair of nodes exhaust its $2n-2$ possible zeros. The derivative at $2\pi$ is n. Further turns add $2\pi$ to the remainder. This proves the distance bound on the whole half-line.

## What is sharp for the two extra unit gaps?

**A finite optimization for any error.** The following characterizes the minimum $\mu$ without a period assumption. Take an $n$ by $n$ positive semidefinite Toeplitz matrix G with unit diagonal. It includes all integer steps $0,\ldots,n-1$, even slot 5 when that slot is unused. The selected principal submatrix is $G_I$. Allow eight positive semidefinite matrices $Q_j$ on the selected indices satisfying

```math
 \sum_{j\in I}Q_j=G_I,\qquad \sum_{j\in I}(Q_j)_{jj}\ge8(1-e).
```

For a separate tolerance at every stop impose the corresponding diagonal bounds instead. The $Q_j$ are the detector effects between the sampled columns. A failure can be assigned to any one of the eight answers. Conversely, for a matrix V of sampled columns with $V^*V=G_I$, use effects $(V^+)^*Q_jV^+$ on their span, with $V^+$ the Moore–Penrose inverse. They sum to identity there and reproduce $Q_j$ since $0\le Q_j\le G_I$. Extend arbitrarily on the complement. This is one detector.

Minimize the following cost $C(G)$ over these constraints.

* For singular G take the unique spectral measure with these moments on $[0,2\pi)$. Its mean is $C(G)$.
* For positive definite G take $w=(\mathbf 1^* G^{-1}\mathbf 1)^{-1}$, with $\mathbf 1$ the all-ones column. Put this much mass at zero and use the singular rule on $G-w\mathbf 1\mathbf 1^*$ for the remaining mass. Again take the mean.

Here is why the construction works. For singular positive Toeplitz data the shift sending each Gram column vector to the next is an isometry on the span of the first $n-1$ vectors, by equality of their inner products. The first linear dependence propagates by shifting, so this span contains the last vector too. The shift is therefore a uniquely determined unitary on the entire span. Its spectral law on the first vector, with phases chosen for $e^{-\mathrm i X}$, gives the required moments and is forced in any realization. This argument allows a diagonal other than one for the residual mass.

For positive definite G the stated w is the largest removable zero-phase mass by conjugation with $G^{-1/2}$. The remainder is singular of rank $n-1$. Its unitary has $n-1$ distinct phases because the first vector is cyclic, and none is zero by maximality. To see optimality, interpolate $x$ by a real trigonometric polynomial of degree $n-1$ at zero and the other $n-1$ nodes with derivative one at all nonzero nodes. The [same zero count](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) works for these unequally spaced nodes. It proves existence and a lower minorant, so the constructed law minimizes mean energy for the given moments. Additional turns only increase the mean. The finite optimization attains its minimum by compactness, allowing the phase interval $[0,2\pi]$ and at most n atoms. Moving any mass at $2\pi$ to zero preserves feasibility.

**Sharp leading change.** With average error, for either eight-stop schedule the minimum satisfies

```math
 \mu_{\min}(e)=\pi(1-1/n)-2L\sqrt{8e}+O(e)\qquad(e\downarrow0).
```

The lower estimate was proved above. For the converse extend W from the selected indices to the full Toeplitz matrix with the same entries on each diagonal. Take G equal to identity minus a small positive multiple $s$ of that extension. There is a spectral law varying smoothly from the uniform n-node law with these moments. Indeed vary $n-1$ independent weights and the $n-1$ nonzero phases. The derivative to the first $n-1$ complex moments is invertible. A real functional annihilating it would give a trigonometric polynomial of degree at most $n-1$ with the same value at every node and zero derivatives at the nonzero nodes. Subtract the constant and the zero count forces the polynomial to vanish. The inverse function theorem applies.

The mean remainder is $O(s^2)$ since the zero node stays fixed and all other contacts are double. Thus the cost is $\pi(1-1/n)-s L^2+O(s^2)$. Represent the selected columns by $\sqrt{G_I}=I-sW/2+O(s^2)$ and measure in the coordinate basis. The total error is the sum of squared moduli of the off-diagonal entries, $s^2 L^2/4+O(s^3)$. Choosing $s=2\sqrt{8e}/L+O(e)$ to meet the tolerance gives the claimed leading coefficient.

### Exact solution if the eight-step clock repeats

For the uniform schedule only, require $e^{-8\mathrm i X}=I$ on the occupied orbit. Reduce each energy to the lowest representative $2\pi j/8$ of its phase. Let $w_j$ be the weights on these eight levels. For any measurement the average success is at most $(\sum_j\sqrt{w_j})^2/8$. To see this, write the vector of eight correct amplitudes as the direct sum of the eight square-root effects applied to the respective translates. Each level contributes a vector of norm $\sqrt{w_j}$ since the effects sum to identity. Apply the triangle inequality. A Fourier measurement attains the bound with the same success at every stop.

For $0<e<7/8$ the minimizing amplitudes $\sqrt{w_j}$ are proportional to $1/(q+j)$ for the unique $q>0$ making the success $1-e$. Indeed

```math
 \left(\sum_j\sqrt{w_j}\right)^2\le
 \left(q+\sum_j j w_j\right)\sum_j\frac1{q+j}.
```

These amplitudes give equality. Their success increases strictly from $1/8$ to one by differentiation and strict Cauchy–Schwarz on the first three inverse-power sums. At zero error use equal weights. At $e\ge7/8$ the ground alone suffices. This solution needs the extra period premise. Without it the finite optimization above allows shifted levels.

For the two controls in the opening table take amplitudes proportional to $1/(q+j)$ on $n$ levels with $q=59,89$ respectively. At $n=9$ merge the unused Fourier answer into one of the eight labels. This leaves all successes at least as high as the nine-slot formula predicts.

## Replay and limits

Run `python3 -IBS noisy_pairs.py` here. The [replay](noisy_pairs.py) calls the [record and date checks](next_pair.py), bounds the four L values with rational trigonometric enclosures, and checks the stated exclusions and Fourier controls. The optimization and asymptotic result are analytic. No physical waiting limit, repeat period, excitation budget or measurement error was obtained from the archived pairs. A source interpretation also requires [coverage of the apparatus](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs) in the weighed region.
