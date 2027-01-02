# Repeating unequal outcome counts can change the accuracy threshold

**2a · [PC-014213](https://openrsi.foundation/openrsi-physics/commons/p/PC-014213/) · conditional theorem.** Two observers want a bound on the error in adding probabilities after merging their questions. When the numbers of answers vary, the total number $N$ of early paths can overstate the accuracy needed. For sufficiently long lists of the form $a,(a,a+1)^r$, counting the last test, the sharp scale is **$N/a$**, where $a$ can grow without bound. This rules out replacing $\rho$ by an absolute positive constant in [the first open question](UNEQUAL.md#what-is-open).

The string theorem below applies to **every fixed finite list of sizes repeated many times**. The accuracy theorem for records here concerns the displayed family of consecutive sizes. In the notation of the previous note the lower scale $\rho A$ has the correct order on these examples and the upper scale A can overestimate it by a factor a. The sufficient length is enormous compared with a. This shows no loss growing with the number of events at fixed a.

[Finite arithmetic and controls](alphabets.py) · [Definitions and background proof](UNEQUAL.md) · [Redundant copies and strict alternation](FRAGMENTS.md)

## What the observers compare

Use the chronological projective histories and records of [Theorem 2 of the preceding note](UNEQUAL.md#the-theorems). The records for different events commute with one another. Each commutes with all later projectors, including the last test. The probability of an incorrect label, averaged on the original family of each event alone, is at most $\varepsilon$. For every subset of merged paths compare the squared norm of the branch sum with the sum of squared norms. Let $\Delta$ be the maximum absolute discrepancy. No division by the probabilities of rare paths is made.

Each measurement at a given date is fixed across branches. Take integers $a\ge4$, $b=a+1$. The first event has $a$ outcomes. It is followed by $r$ repetitions of $(a,b)$, **including the last test** as the final $b$. Thus $m=2r$ early events and

```math
D=ab,\qquad N=aD^r/b,\qquad Z=N\varepsilon/a .
```

**Theorem.** For each such $a$, all sufficiently large $r$ and every $0\lt \varepsilon\le1$, the supremum over experiments in this model obeys

```math
0.009\sqrt Z+0.00019 Z \ \le\ \sup\Delta\ \le\ 38\sqrt Z+324 Z .
```

A finite sufficient length is given below. It is very large. The lower bound uses two separately exactly consistent families and a single imperfect record. With the lower constants of [the alternating construction](FRAGMENTS.md), the lower order also holds with strict alternation and redundant, conditionally accurate whole labels.

Here the preceding note has $Q=N$ and $A=N\varepsilon$. Along these schedules with $a\to\infty$ and sufficiently many repetitions for each $a$, take $\varepsilon=\sqrt a/N$. The worst discrepancy tends to zero although $Q\varepsilon=\sqrt a$ diverges. This concerns a guarantee over all experiments with the specified outcome counts. It leaves intact the earlier necessity statement for $\rho$ bounded away from zero and [Titov's binary result](https://github.com/OpenRSI-Foundation/physics-commons/issues/5060).

## The norm of repeated strings

**Notation in the string proof.** The letter r counts repetitions, b can index an outcome and h bounds the affinity. The lengths T and S count individual measurements and R counts repetitions in a segment. Q denotes a spectral projection here. In the record comparison, T again denotes the last test, $b=a+1$, Q in $Q=N$ is the previous note's weight and $Z=N\varepsilon/a$ measures the error scale. These symbols are local to each argument.

Fix a list of $s$ alphabet sizes $n_1,\ldots,n_s\ge2$ and write

```math
D=\mathrm{lcm}(n_1,\ldots,n_s),\qquad P=\prod_i n_i .
```

In this part $D$ always denotes the least common multiple. For the list $(a,b)$ it equals $P=ab$. Use $r$ repetitions of the **sizes**. The measurements can be different at every date, on any Hilbert space. At each date the measurement is a partition of the identity into orthogonal projections, allowing zeros. Write $W_x$ for the ordered product on a path $x$, latest on the left. Define

```math
f_r=\sup P^{-r/2}\sum_x|\langle v,W_xu\rangle|,
```

over such measurements and unit vectors $u,v$. Choosing a separate phase for each term shows that this is equivalently the supremum of $P^{-r/2}\Vert \sum_x c_x W_x\Vert$ for $|c_x|\le1$.

**String theorem.** $f_r\to1/\sqrt D$ as $r\to\infty$. In particular, for the explicit lengths below, $f_r\le2/\sqrt D$. The lower bound $f_r\ge1/\sqrt D$ at every length follows by [Lemma 3](UNEQUAL.md#proof-of-the-lower-bounds) with dimension $q=D$: take one input basis vector and one final Fourier vector. Each matrix element then has modulus $(DP^r)^{-1/2}$. We prove the upper bound in two steps. The first excludes uniformly spread outcomes in dimension below $D$. The second shows why using a larger space cannot remove the loss.

**One good length suffices.** The sequence $f_r$ is nonincreasing. Resolve the first block of an $(r+1)$-block experiment, writing $A_y$ for each of its P path products. On the remaining r blocks apply the definition to $A_yu$ after normalization, omitting zero vectors. This bounds the normalized sum by $f_r P^{-1/2}\sum_y\Vert A_yu\Vert \le f_r$ by Cauchy–Schwarz, since $\sum_y\Vert A_yu\Vert ^2=1$.

## 1. A uniform distribution test below dimension D

For initial density $\sigma$, the path probabilities here are $p_x=\operatorname{Tr}(W_x\sigma W_x^\ast)$, with intermediate outcomes actually resolved. This distribution is a tool in the norm proof. It does not assume the probability-sum rule under investigation. For $R$ paths write

```math
H(p)=R^{-1/2}\sum_x\sqrt{p_x}.
```

This is their affinity with the uniform law. It is at most one. If an event has probabilities differing by $c$ or more between the two laws, $H(p)\le\sqrt{1-c^2}$. Indeed, half the sum of absolute differences dominates the event discrepancy. Factor each difference into a sum and difference of square roots and apply Cauchy–Schwarz.

For a projective measurement $(E_b)$ write $\Phi(\rho)=\sum_b E_b\rho E_b$. This is an orthogonal projection in Hilbert–Schmidt norm $\Vert \cdot\Vert _2$. Starting from any density operator, let $\rho_i$ denote the state after $i$ measurements with the outcomes ignored. With trace norm denoted by $\Vert \cdot\Vert _1$ we use

```math
\sum_i\Vert \rho_i-\rho_{i-1}\Vert _2^2 =\operatorname{Tr}\rho_0^2-\operatorname{Tr}\rho_{\rm end}^2\le1 .
```

Thus among $B$ consecutive disjoint segments of $T$ measurements each there is a segment in which the sum is at most $1/B$. Its starting density $\rho$ differs from every subsequent density in the segment by at most $\zeta=\sqrt{T/B}$ in Hilbert–Schmidt norm. Each event projection $E$ there commutes with its own immediate output density. Hence $\Vert [E,\rho]\Vert _2\le2\zeta$. If a spectral projection $Q$ of $\rho$ is separated from its complement by a gap $g$, expanding in an eigenbasis gives

```math
\Vert (1-Q)E Q\Vert _2\le2\zeta/g .
```

Now restrict dimension to $d\lt D$. Set

```math
\delta=\frac1{2D^2},\quad t=256D^7,\quad T=st,\quad B=(32TD^5)^2 T,\quad h=\sqrt{1-\frac1{256D^6}} .
```

We claim $H(p)\le h$ on $Bt$ repetitions from **every** initial density in that dimension. Take the segment above, aligned with $t$ whole repetitions. Its starting density satisfies $\Vert \rho\Vert \ge1/d\gt 1/D$. Divide $[1/(2D),1/D]$ into $D$ equal intervals. One interior contains no eigenvalue because $d\lt D$. Take $Q$ above its midpoint. Its rank $k$ is in $[1,d]$, the gap is at least $1/(2D^2)$, and $\rho\ge Q/(2D)$. In the segment

```math
\Vert (1-Q)E Q\Vert _2\le4D^2\zeta=:e,\qquad \zeta=1/(32TD^5).
```

Consider the same segment started instead in $\tau=Q/k$. For each measurement there,

```math
\Vert \Phi(Q)-Q\Vert _2^2=\sum_b\Vert (1-Q)E_bQ\Vert _2^2\le De^2 .
```

The equality follows by expanding both sides as $\operatorname{Tr} Q-\sum_b\operatorname{Tr}[(QE_bQ)^2]$, where the square is inside the trace. Thus $\Vert \Phi(\tau)-\tau\Vert _1\le De$ using rank at most $D$. Each such map contracts trace norm on Hermitian inputs, by positivity and trace preservation applied to the positive and negative parts. The actual state from $\tau$ therefore stays within $TDe$ of $\tau$ in trace norm throughout.

The trace of $QEQ$ is within $2e^2$ of an integer. Round each eigenvalue $z\in[0,1]$ to the nearer of zero and one. Its error is at most $2z(1-z)$ and the sum of $z(1-z)$ is $\Vert (1-Q)EQ\Vert _2^2$. Consequently every single-outcome marginal from $\tau$ differs from a multiple of $1/k$ by at most

```math
TDe+2e^2\le 1/(2D^2).
```

Here and below a marginal uses the nonselective evolution up to that measurement.

Some $n_i$ does not divide $k$, since $k\lt D$. At that position in every repetition, $1/n_i$ is at least $1/(k n_i)\ge1/D^2$ from every multiple of $1/k$. Take the indicator of the first outcome, subtract $1/n_i$, and choose its sign separately at each occurrence so that its expectation from $\tau$ is at least $\delta$. Call the average over these $t$ occurrences $Y$. The signs are fixed in advance from the marginals. Since $Y\le1$, the event $Y\ge\delta/2$ has probability at least $\delta/2$ under $\tau$. Under the actual segment input $\rho\ge\tau/(2D)$ it has probability at least $\delta/(4D)$. Probabilities of this event are linear and positive in the segment input. Under the uniform law on **all strings**, the occurrences are independent, with centered variables of variance at most one. Chebyshev gives probability at most $4/(t\delta^2)=\delta/(8D)$. The event only looks at the selected segment, so these are also probabilities on the full $Bt$ repetitions.

The gap is at least $\delta/(8D)=1/(16D^3)$. This proves the claimed affinity bound. Conditioning on each prefix with positive probability leaves a density in the same dimension. Summing square roots over the next block first therefore multiplies the affinity bound by $h$. For $wBt$ repetitions we obtain $h^w$.

## 2. Isolating the spectral part that can contribute

Take any integer $w\ge1$ and $0\lt \gamma\le1$, and set

```math
R=wBt,\quad S=sR,\quad J=\left\lceil (16D^2S/\gamma^2)^2 S\right\rceil .
```

We prove for $r\ge JR$ that

```math
f_r\le\sqrt{1/D+\gamma}+h^w+\gamma .
```

Start from $|u\rangle\langle u|$ in any dimension. All nonselective states along a finite list have finite rank. Choose a segment of $R$ repetitions from the first $J$ such segments by the purity argument, now with $\zeta=\sqrt{S/J}$. Use the density $\rho$ at its start. Divide $[1/D,1/D+\gamma]$ into $D$ equal intervals. Since fewer than $D$ eigenvalues exceed $1/D$, one interior contains no eigenvalue. Let $Q$ be the projection above its midpoint. Then

```math
\operatorname{rank}Q<D,\qquad \Vert (1-Q)\rho(1-Q)\Vert \le1/D+\gamma,\qquad \Vert (1-Q)E Q\Vert _2\le 2D\zeta/\gamma
```

for every segment event projection $E$. If $Q=0$, omit the high part below.

**The low part.** Write each path product as $C_z B_y A_x$ for the parts after, inside and before the segment. Insert $1-Q$ or $Q$ between $B_y$ and $A_x$, and use the triangle inequality for absolute values. For the term with $1-Q$, Cauchy–Schwarz over all strings bounds the normalized sum by the square root of

```math
\sum_{x,y,z}|\langle v,C_zB_y(1-Q)A_xu\rangle|^2 =\langle v,\Phi_{\rm rest}((1-Q)\rho(1-Q))v\rangle \le 1/D+\gamma .
```

Here $\rho=\sum_x A_x|u\rangle\langle u|A_x^\ast$ and the remaining nonselective maps comprising $\Phi_{\rm rest}$ are unital and positive.

**The high part.** For $Q$, apply Cauchy–Schwarz over $x,z$ separately for each $y$. Summing over $z$ uses $\sum_z C_z^\ast|v\rangle\langle v|C_z\le I$. Thus the high part is at most

```math
P^{-R/2}\sum_y\sqrt{\operatorname{Tr}(B_y Q\rho Q B_y^\ast)} .
```

It remains to bound this expression by an affinity in the fixed space $Q\mathcal H$, allowing a small perturbation. The mass $\operatorname{Tr}(Q\rho Q)$ is at most one, so we can normalize this input.

**Replacing the segment measurements on the high part.** Let $I_0:Q\mathcal H\to\mathcal H$ be inclusion. For one segment measurement $(E_b)$ put $X=\sum_b E_b Q E_b$. By the same trace identity as above,

```math
\Vert X-Q\Vert _2\le 2D^{3/2}\zeta/\gamma .
```

Round $X$ at $1/2$ to a projection $Q'$ which commutes with every $E_b$. Then

```math
\Vert X-Q'\Vert _2^2\le \operatorname{Tr}(X-X^2)=\Vert X-Q\Vert _2^2, \qquad \Vert Q'-Q\Vert \le 4D^{3/2}\zeta/\gamma=:\xi .
```

In particular $4S\xi\le\gamma$ by the choice of $J$. Since $\xi\lt 1$, each projection is injective on the range of the other and the two finite ranks coincide. The polar isometry $V$ of $Q'I_0$ maps $Q\mathcal H$ onto $Q'\mathcal H$ and satisfies $\Vert V-I_0\Vert \le2\xi$. Indeed $Q'I_0$ differs from $I_0$ by at most $\xi$ and its singular values lie in $[1-\xi,1]$.

The operators $F_b=V^\ast E_b V$ form a projective measurement on $Q\mathcal H$ and $E_bV=VF_b$. For a vector $z$ there, the difference between the two lists $(E_b I_0z)_b$ and $(I_0F_bz)_b$ has direct-sum norm at most $4\xi\Vert z\Vert$. Insert $V$ in place of $I_0$ in both lists and use the isometry of each measurement list. Choose $V$ separately at each date. The space $Q\mathcal H$ and inclusion $I_0$ stay fixed. Telescoping the list differences over the $S$ measurements costs at most $4S\xi\le\gamma$ for a unit input. For a mixed input use the same estimate on each eigenvector with square-root weight, in orthogonal copies of the space. The norm for each path is then the square root of its probability.

The reverse triangle inequality for each path and Cauchy–Schwarz over the $P^R$ paths now bound the change of normalized sum by $\gamma$. Step 1 bounds the affinity of the replacement list by $h^w$. This proves the high part estimate, and hence the bound on $f_r$. Sending $\gamma$ to zero and $w$ to infinity proves the string theorem.

**Explicit length for a factor two.** Take

```math
\gamma=1/(4D),\qquad w=2048D^7 .
```

Then $h^w\le\exp(-w/(512D^6))=\exp(-4D)\lt 1/(4D)$, so $r\ge JR$ suffices for $f_r\le2/\sqrt D$. The finite constants above are chosen for a proof, with no claim on the first length exhibiting the effect.

## Applying the string bound to the record comparison

Return to $d_1=a$, followed by $r$ pairs $(a,b)$ with $b=a+1$ and terminal size $K=b$. Use $r\ge\max(4,a,JR)$ with $s=2,D=ab$ and the explicit parameters above. In the notation of [the upper proof](UNEQUAL.md#proof-of-the-upper-bounds), $G_i=N/(d_1\cdots d_i)$ for $i\ge1$. For the strings strictly after event $i$, including $T$, let $c_i$ bound the norm of their sum with arbitrary coefficients of modulus at most one. We can use

```math
c_1=2\sqrt{G_1/a},\qquad c_i=\sqrt{G_i}\quad(i\ge2).
```

At $a=4$ this choice of $c_1$ equals the bound from Lemma 2. The strict gain begins at $a=5$. Indeed the first suffix has $D^r$ paths and $G_1=D^r/b$. Apply the string theorem to that suffix, and Lemma 2 of the preceding note elsewhere.

Here is the precise change in the earlier comparison. Let $\omega_i$ be the sum of $\sqrt{d_j\varepsilon}$ over earlier events in the family of $i$. For a selected set of merged paths write $\delta_{\ast}$ for the distance between its coherent sum and the sum with all early events replaced by their records. As in the preceding proof, dilate the records to commuting projections and replace earlier events first. The term with replacement at $i$ has the form $\sum_g R_g\Xi_g\psi$ for prefix labels $g$, with

```math
\Xi_g=\sum_l C_l(P^i_l-R^i_l).
```

Each $C_l$ sums selected strings strictly after $i$. Both $C_l$ and $C_l-C_k$ have norm at most $c_i$. For $i\ge2$, $\Vert \Xi_g\Vert \le c_{i-1}+c_i$: the event sum is a selected string sum after $i-1$, while each $C_l$ preserves the orthogonal record sectors for $i$. Commutation lets the earlier record projections $R_g$ pass through $\Xi_g$. Replacing the earlier records of $i$'s own family by its actual prefix costs at most $(c_{i-1}+c_i)\omega_i$ in norm by the prefix estimate. There is no prefix cost at $i=1$. In sector $R^i_k$ the remaining error is a sum over $l\ne k$ involving $(C_l-C_k)R^i_kP^i_l$. Cauchy–Schwarz over $l$ and summing squared norms over the orthogonal sectors costs at most $c_i\sqrt{(d_i-1)\varepsilon}$ in norm, by the measured error on the original family. Thus

```math
\delta_{\ast}\le\sum_{i=1}^m c_i\sqrt{d_i\varepsilon} +\sum_{i=2}^m(c_{i-1}+c_i)\omega_i .
```

The improvement to $c_1$ enters **both** the first replacement and the second prefix cost. Its total coefficient is at most $2\sqrt{a\varepsilon}$. The coefficient of $c_i$ for $i\ge2$ is at most $2i\sqrt{b\varepsilon}$. Since $G_i\le N/a^i$,

```math
\delta_{\ast}\le 4\sqrt Z+2\sqrt{bN\varepsilon}\sum_{i\ge2}i a^{-i/2} \le (4+12\sqrt{b/a})\sqrt Z\le18\sqrt Z .
```

We used $\sum_{i\ge2}i x^i=x^2(2-x)/(1-x)^2\le6x^2$ for $0\le x\le1/2$.

The distance $B_{\ast}$ between the two lists of all branch vectors in the preceding proof satisfies

```math
B_{\ast}\le m^2\sqrt{b\varepsilon}=4r^2 b D^{-r/2}\sqrt Z\le\sqrt Z .
```

Indeed $r^2\le2^r$ for $r\ge4$ and $4b(2/\sqrt D)^4=64/(a^2 b)\le1$. The explicit comparison $2\delta_{\ast}+\delta_{\ast}^2+2B_{\ast}$ proves the upper bound.

For the lower bound take $j=1$ in [Theorem 1(b)](UNEQUAL.md#the-theorems). Here $A_1=N\varepsilon$, $M_1=b$, $\ell_1=ab$ and $\rho_1=1/a$ since $H_1\ge ra$ and $r\ge a$. Thus $\rho_1 A_1=Z$, as required. This resolves the absolute-constant question for the full class by a counterexample family. It does not give the exact threshold for every nonrepeating list or a short experimental schedule.

Run **python3 -IBS alphabets.py** for the arithmetic and small controls. The proof covers arbitrary lengths by inequalities. No simulation at the sufficient length or identification of the required quantum instruments on the repair law is assumed.
