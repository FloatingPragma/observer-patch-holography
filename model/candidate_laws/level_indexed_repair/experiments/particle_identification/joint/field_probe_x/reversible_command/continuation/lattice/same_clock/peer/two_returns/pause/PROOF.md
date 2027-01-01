# Testing a common delay with a finite number of contacts

**2a · Conditional on the [clock model](README.md).** A closed predictor must give the correct pair of bits with certainty on a fresh copy at any queried contact. Use the same fixed readout and time-independent Hamiltonian bounded below throughout. No step index, new input or previous measurement can aid the prediction. For the delay tests all preparations must be time translates of the same state. The state can be mixed. There is no dimension or hidden return assumption.

Write $X=(E-E_0)\delta/h$ for the dimensionless energy in the initial spectral distribution, $e=\mathbb E X$ and $\phi(t)=\mathbb E\exp(2\pi i tX)$. Time here is in **proposed equal contact intervals at P**. Distinct certain answers to a common query have orthogonal supports. Undoing a common delay preserves orthogonality, so the expectation of the relative evolution vanishes. This gives $\phi(t)=0$ at the difference $t$ of the two query dates, for either sign of $t$.

## The measured witnesses

Index the eight trials by grant count k. For any two trials and integer lag j with $|j|\le56$, the 64 contacts allow eight consecutive comparisons. The [reader](read.py) checks that some pair differs exactly when

$$
j\not\equiv0\pmod8\quad\text{or}\quad k_1-k_2\not\equiv0\pmod4.
$$

Indeed S has primitive period eight. Once S matches for eight steps, F sees the residual grant difference modulo four. The original two interventions have the k=1 and k=3 words. The 32 possible starts have mutually distinguishable continuations. Orthogonality after a common future delay forces at least 32 dimensions for any sharp autonomous description covering all four phases, even with separate initial states.

On one trial $\phi(1),\ldots,\phi(7)$ vanish. By the [uniform interpolation inequality](../../../../../../../../../../collective_current/phase_transport/paired_clock/return_phase/ENERGY.md) with d=8, $e\ge7/16$. This is attainable with a separate setting. Use four identical copies of an eight-position Fourier clock, one per phase. Prepare the selected copy and assign its positions their recorded pairs. The energy bound prices the clock, with no extra cost assumed for choosing the copy.

## Three or four arbitrary delays

Take m=3 for the original trials or m=4 including k=2. Suppose their starting times $s_r$ span at most eight contacts. Subtract the earliest date and put $\alpha_r=s_r-\lfloor s_r\rfloor$. Distinct trials in this set have different relative phases, so for $r\ne q$,

$$
\phi(\alpha_r-\alpha_q+j)=0,\qquad |j|\le48 .
$$

The integer parts of the starting times cost at most eight of the 56 available lags. If the same fractional delay occurred twice, this would already contradict $\phi(0)=1$.

**A finite window on energy.** Take $L=49$ and choose a real variable Y independent of X with density on $[-1/2,1/2)$

$$
K(y)=\frac{2}{L+1}\left|\sum_{\ell=1}^{L}
  \sin\left(\frac{\pi\ell}{L+1}\right)e^{2\pi i\ell y}\right|^2 .
$$

Use its periodic extension in integrals below. Its Fourier degree is 48, its integral is one and it is even. The adjacent coefficient product sum gives $\mathbb E\cos(2\pi Y)=\cos(\pi/(L+1))$ by the sine addition formula with zero endpoints. Since $|\sin(\pi y)|\ge 2|y|$ on the interval,

$$
\mathbb E Y^2\le\frac{1-\cos(\pi/(L+1))}{8}
\le\frac{\pi^2}{16(L+1)^2}<v=\frac1{4000}.
$$

Set $a=1/10$ and split $X-Y+a=N+R$ into integer floor N and fractional part R. The first seven Fourier moments of R still vanish by independence. Hence $\mathbb E R\ge7/16$ by the same inequality. Also $N\ge-1$ and $\Pr(N=-1)\le\Pr(Y>a)\le v/(2a^2)$ by evenness.

**Limiting the weight in each integer band.** For any integer n and real x, let

$$
P_n(X,x)=\left|\frac1m\sum_r e^{2\pi i\alpha_r(X-x-n)}\right|^2 .
$$

The cross terms integrate to zero against $K(X-x)$ by the 48-lag identities. Therefore

$$
\mathbb E_X[K(X-x)P_n(X,x)]=\mathbb E_X[K(X-x)]/m .
$$

Integrate over $-a\le x<1-a$. Equivalently draw Y as above and use $x=R-a$, because for each fixed X the translated variable $X-Y$ reduced into this interval has density $K(X-x)$. The right side integrates to $1/m$. On $N=n$ the phase argument $X-x-n$ equals Y. Rotating all terms by $e^{-\pi iY}$ makes their real parts at least $\cos(\pi Y)\ge0$. Thus $P_n\ge1-\pi^2Y^2$ on this event. Elsewhere it is nonnegative. This proves

$$
\Pr(N=n)\le1/m+\pi^2\mathbb E[Y^2\,\mathbf 1_{N=n}] .
$$

Bound N from below by truncating it at $m-1$. Subtract from $m-1$ the possible deficits for $n=-1,0,\ldots,m-2$ and use $\pi^2<10$. The sum of the error terms weighted by $m-1-n$ for nonnegative n is at most $10(m-1)v$. Consequently

$$
e=\mathbb E N+\mathbb E R-a
\ge \frac{m-1}{2}+\frac7{16}-a-\frac{mv}{2a^2}-10(m-1)v .
$$

This gives **259/200** for three and **89/50** for four. These lower bounds need not be optimal.

## One delay repeated up to seven times

Let $0\le s\le8$ be the extra duration per grant. Among the eight fractional parts of $0,s,\ldots,7s$ two are at circular distance at most $1/8$. Thus $|rs-j|\le1/8$ for some $1\le r\le7$ and $0\le j\le56$. When r is divisible by four and j by eight, halve both and continue until at least one divisibility fails. This preserves the bounds and only shortens the span. Trial r and trial zero at the compensating lag have different answers by the measured witnesses.

Thus $t=|rs-j|$ is positive and $\phi(t)=0$. The d=2 interpolation inequality applied to $tX$ gives $te\ge1/4$, hence $e\ge2$. Equality requires $t=1/8$ and $tX$ supported on $0,1/2$. Then X is supported on 0 and 4, contradicting $\phi(1)=0$. So **e exceeds 2**. The argument uses only the seven grants actually tested.

**Eighth grant.** The [follow-up](PLAN.md#after-reading-the-first-seven-grants) checks the same witness condition on 72 contacts, with trial counts 0 through 8 and lags up to 64. Nine fractional parts give $t\le1/9$, including the same halving argument. Now $e\ge9/4$, with equality requiring X supported on 0 and $9/2$. This violates $\phi(2)=0$, so **e exceeds 9/4**.

## Why an extra clock budget can still fit

For m independent delays use $8m$ uniformly occupied energy levels with $X=j/8$ for $0\le j<8m$, in an equal coherent superposition. Its positions every $1/m$ contact are orthogonal. Start the m trials at $0,1/m,\ldots,(m-1)/m$ and assign each intervening position its observed pair. All repeat after eight contacts. This gives $e=(8m-1)/16$. For repeated grants take $m=8$ and $s=1/8$, using two starts per relative phase. The readout for k and k+4 agrees, while the internal positions differ. This clock fails to restore the original output after eight grants because it advances by one full contact, as tested in the follow-up. Taking $m=9$ and $s=1/9$ instead fits the expanded set. None of these constructions purports to generate the payments, detector or clock spacing.

These examples allow hidden distinctions between the observed positions. If instead the *entire state* were restored after eight steps and after four identical grants, a single delay could not fit. For a nonstationary state its stabilizer under continuous time translation is a closed proper subgroup of the real line. A return makes this subgroup the integer multiples of one positive period. The contact step has order eight modulo that period and the grant has order four by the distinct measured continuations. The only elements of order four are then the second and sixth powers of the step. Both change S. P observed no such change. The recordings alone do not establish either hidden restoration.
