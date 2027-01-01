# How many cells replace a missing time reading?

**[PC-000313](https://openrsi.foundation/openrsi-physics/commons/p/PC-000313/) · 2a · One reading with no supplied date.** Bob tries to identify the conserved sign of T on the [same preparation](README.md). He knows the vector $\psi$, the couplings and the interval, with equal sign priors. He must use one detector for every $t\in[32,N^{1/3}]$. He cannot query the pointer, change the input or ask another reader for the date. He chooses the collection before seeing trial outcomes. Any joint or adaptive reading within that fixed collection is allowed. He must answer on every trial.

For a typical calibration, the number of cells required for **90% success uniformly in time** obeys the following bounds.

| What Bob can read | Cells required |
|---|---:|
| Decoded labels and an external time input | $N/2+1$ |
| Decoded labels alone | $N/2+(5/12)\log_2 N+O(1)$ |
| Decoded labels and the S registers in the same cells, with no date or S sign given | Between $N/2+1$ and $N/2+O(1)$ |

The first result is [the timed calculation](FRAGMENTS.md). The other two compare detectors for the same T history with different physical access. The constant offset in the last row is unresolved. This is an example where an internal clock removes a growing information cost. The model still has a supplied time parameter.

## Setup

Let $A$ contain $k$ cells. Use $a=2^k$, $b=2^{N-k}$, $r=a/b$, $L=N^{1/3}-32$ and $M=L\sqrt N$. Write $\rho$ for the reduction of the initial label vector to $A$ and set
$$
 V(u)=\exp(-iu\sum_{j\in A}g_j Z_j),\qquad
 \rho_v(t)=V(vt)\rho V(vt)^\dagger,\quad v=\pm1.
$$
We work on the original, aligned preparation. By the [bound on R](README.md#interference-and-entanglement), every final success probability differs by $o(1)$ from this ideal calculation, uniformly, even if R is discarded. No undoing of a rotation with an unknown time is required. The S registers, when available, are independent of the decoded labels at each fixed time conditional on either S sign.

It suffices to consider $|k-N/2|\le \lceil\log_2 N\rceil$. Smaller collections can be enlarged for impossibility results. Larger ones can discard cells for constructions. The following estimates hold simultaneously for all such sets with probability tending to one.

### A uniform phase estimate

For $|u|\le2N^{1/3}$,
$$
 B_A(u)=\sum_{j\in A}\sin^2(g_j u)\ \ge\ cN\min(u^2,1),\qquad
 |a^{-1}\operatorname{Tr} V(u)|^2\le e^{-B_A(u)}
$$
for an absolute $c>0$. Through $|u|=1/2$ use $\sin^2(g_j u)\ge4u^2/\pi^2$. Above that, count sites within $d=1/64$ of a multiple of $\pi$ in phase. By spacing they number at most
$$
 (|u|/\pi+2)(2dN/|u|+1)<N/4
$$
for all large $N$. At least a fixed fraction in any such $A$ contributes $\sin^2 d$ or more. The trace estimate follows by multiplying cosines.

## The cost of using the labels alone

First let $t$ be uniform on the interval. Any uniformly accurate detector must work under this prior. Denote the time average of each $\rho_v$ by $\bar\rho_v$. The Haar two-copy identity gives
$$
 \mathbb E(\rho\otimes\rho)=\frac{bI+\mathrm{Swap}}{a(ab+1)},\qquad
 a\,\mathbb E\operatorname{Tr}\bar\rho_v^2-1
 =\frac{\mathbb E_{t,s}|\operatorname{Tr}V(t-s)|^2-1}{ab+1}.
$$
Here $s,t$ are independent uniform times and the trace is unnormalized. The density of $t-s$ is at most $1/L$. Integrating the Gaussian near zero and the exponential tail gives $\mathbb E_{t,s}|a^{-1}\operatorname{Tr}V(t-s)|^2\le C/M$. Cauchy–Schwarz bounds $\mathbb E\|\bar\rho_v-I/a\|_1$ by $\sqrt{Cr/M}$. Consequently the mean trace distance between the two averaged signs is at most $\sqrt{Cr/M}$. Each such distance is 2-Lipschitz in $\psi$. [Sphere concentration](https://arxiv.org/pdf/quant-ph/0407049#page=5) and a union bound over all sets change the upper bound by $o(1)$ for a typical vector. This bound permits the detector and set to depend on $\psi$.

Thus $r/M\to0$ leaves only chance on average. Even a sufficiently small fixed ratio rules out uniform 90% success.

### One fixed detector that works

For $k\ge N/2$ let $P$ be the support projection of $\rho$. Its rank is $b$ almost surely. We need two estimates.

1. Moving a template by $\delta$ changes its trace distance from the original by at most $C\sqrt N|\delta|$. Indeed on the full vector the change in norm is bounded by $|\delta|$ times the square root of the second moment of $\sum_{j\in A}g_j Z_j$. The Haar mean of this moment is $\sum_{j\in A} g_j^2\le4N$. The operator norm of its square is at most $4N^2$. Sphere concentration at tolerance $N$ therefore gives the bound for all sets together.
2. For each required difference between opposite signs, $u=q+t$ with $q,t$ in the positive interval,
$$
 \|PV(u)P\|\le C/\sqrt r .
$$
Here and below the unmarked matrix norm is operator norm. Write $P=WW^\dagger$ for a Haar isometry with $b$ columns. For fixed unit $x$ in dimension $b$, $Wx$ is uniform in dimension $a$. The quadratic form of $V(u)$ on $Wx$ concentrates around its normalized trace, exponentially small by the phase estimate. Real and imaginary parts have tails $C_1\exp(-c_1 a\epsilon^2)$. Use $\epsilon=C_2\sqrt{b/a}$ and a $1/4$-net of at most $9^{2b}$ unit vectors. Apply the Hermitian net bound separately to real and imaginary Hermitian parts, each losing at most a factor two by approximation. Taking $C_2$ large makes failure exponentially small in $b$. A time mesh of spacing $1/(N\sqrt r)$ suffices by the generator bound $2N$. Its size is polynomial here. A union bound includes every set. This argument uses only the marginal Haar law of each support.

Take a grid of positive templates of spacing $\eta/\sqrt N$, adding the endpoints. Form
$$
 K=\sum_q V(q)P V(q)^\dagger,\qquad E=I-\lambda(K+\lambda I)^{-1},\quad \lambda>0.
$$
Guess positive on effect $E$. On a positive template its success is at least $1/(1+\lambda)$ by inverse order, because $K$ dominates that template's projection. At the true positive time subtract at most $C\eta$. For a negative input, $E\le K/\lambda$ and the second estimate bounds the acceptance of each projection by $C^2/r$. The false-positive probability is at most $C' M/(\eta\lambda r)$.

Choose $\lambda,\eta$ small fixed constants, then $r/M$ sufficiently large. This gives uniform 90% success. For $r/M\to\infty$, the errors tend to zero by choosing both constants to decrease slowly. Since $r=4^{k-N/2}$ and $M\sim N^{5/6}$, the stated coefficient follows. This locates the transition up to an additive constant in cell count.

## Use a clock in the same collection

First measure the S registers by the [X or Y procedure](README.md#reading-s-without-knowing-the-interrogation-time), now with signed grid spacing $1/\sqrt N$. Let $\widehat t$ be the absolute value of the maximizing signed template. For every fixed large $D$, uniformly in the true signed time $\tau$,
$$
 \Pr(|\widehat t-|\tau||>D/\sqrt N)\le C e^{-c' D^2}+o(1).
$$
To see this, compare each template $q$ to a nearest template $q_0$. Its expected **total** score deficit is $2[B_A(q-\tau)-B_A(q_0-\tau)]$, at least $c_2 N\min(|q-\tau|^2,1)$ outside the indicated neighborhood for sufficiently large $D$. The nearest template costs only $O(1)$ in total. The range length of each independent score difference is bounded by $C_3\min(|q-\tau|,1)$ there, by the bounded frequency and the mean value theorem. Hoeffding gives a tail $\exp[-c_3 N\min(|q-\tau|^2,1)]$. Sum it over grid shells, with only a bounded number of templates per shell of width $1/\sqrt N$. The distant polynomially many templates contribute $o(1)$. Taking absolute value cannot increase the time error.

Now apply the previous label test using only templates within $(D+2\eta)/\sqrt N$ of $\widehat t$. The action conditioned on a clock result defines one fixed measurement. On the good clock event a positive template is close enough, and there are only $O(1+D/\eta)$ templates in the false-positive bound. Choose $D$ large, $\eta,\lambda$ small, then $r$ a sufficiently large **constant**. This gives 90%. If $r\to\infty$ one can let $D$ grow and $\lambda,\eta$ shrink slowly for vanishing error. The lower bound follows by giving the reader the exact time. At a fixed time the S array adds the same factor on either T sign.

## A timing ambiguity the control exposes

Flip the checks on $D_R$ as in the [equal-entropy control](README.md#what-decides-whether-there-is-a-record). Even with R's sign given as positive, the two T branches now use generators $3G-J$ and $G-J$. Compare the positive T sign at $t$ to the negative T sign at $3t$, with both times in the interval. Their label phases differ only by $2tJ$, causing $o(1)$ trace distance on typical vectors. A label-only reader cannot have high success for both signs uniformly even with every cell. In particular, the two conditional errors sum to at least $1-o(1)$ across these dates. The S time reading can distinguish the dates. This illustrates why removing an unknown rotation by assuming a known time would change the comparison.

[Finite checks](untimed.py) verify the purity identity by summing basis indices, the two rates, the alias and the operator inequalities on small examples. Run **python3 -IBS untimed.py**. The logarithmic threshold is an asymptotic theorem for this partition, ensemble and access rule.
