# A relay with no source flags and a small success threshold

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Each outer laboratory compares its individual sign with the relay's report. With three independent quantum sources, one finite example admits independent classical sources at success 0.18559293 and excludes them at 0.18559294. Shared randomness reproduces the complete table even before erasure.

For $n\ge2$ let $I_n$ be the infimum of the critical success probabilities over **complete** tables from independent quantum sources that admit a shared-randomness model before erasure. Use two settings and two outcomes per wing, finite relay reports and no relay setting. The independent classical model can adapt its source distributions to each target. We obtain

```math
2^{-n}\le I_n\le u_n^n,\qquad u_n^n=(1-u_n)^{n-1},\quad \tfrac12\lt u_n\lt \tfrac23,\qquad
2^n u_n^n\longrightarrow\sqrt2 .
```

The displayed lower bound is [the fixed-prior guarantee](POSITIVE.md). For two wings [a stronger universal bound](UNIVERSAL_PAIR.md) gives $I_2\ge1/3$. For every n [the measured minority frequencies](MARGINS.md) give a matching lower bound in the limit studied here. The upper bound comes from the family below. We give its **exact finite threshold** and a model attaining it, failures included. The gap for arbitrary tables remains open. [Theorem 4 on full correlations](STAR.md#quantum-sources) uses only report frequencies and products of all signs, so these tests of individual signs do not contradict it.

[Exact arithmetic replay](common_command.py) · [Two sources](ASYMMETRIC.md) · [Earlier many-source bound](RARE_LIMIT.md)

## Which trials the observers compare

Assign an identifier to every attempt before the relay can select it. Outer laboratories $1,\ldots,n$ each choose between Pauli measurements $Z,X$ and record a sign. Settings are independent of one another and the sources. The relay records a label from $H_0,H_1,\ldots,H_n,R$. Every label including $R$ counts as success. In the target an independent coin erases the report with probability $1-\eta$. All laboratories keep that attempt and compare the same identifier, now with a separate failure label.

A classical rival uses n independent variables, each shared by one wing and the relay. Each wing has access only to its own variable, setting and private randomness. The relay may select reports and failures using all source variables and private randomness. Shared randomness relaxes the independence constraint. Write $C$ for the largest success rate at which independent sources can reproduce every joint probability in the target. Further independent erasure then gives any smaller rate.

## A measurement on independent pairs

Take $0\lt t\lt 1$ and put

```math
p=\frac{t^2}{1+t^2},\qquad \omega=\frac{1}{1+nt},\qquad \gamma=\omega(1-p)^n .
```

Every source sends one half of $(|00\rangle+t|11\rangle)/\sqrt{1+t^2}$ to its wing and the other half to the relay, with no flags. Write $u_\pm=(\pm t|0\rangle+|1\rangle)/\sqrt{1+t^2}$. At the relay take unit vectors

```math
v_0=u_-^{\otimes n},\qquad v_i=|0\rangle_i\bigotimes_{j\ne i}u_{+,j}\quad(1\le i\le n).
```

The effects are $H_i=\omega|v_i\rangle\langle v_i|$ for $0\le i\le n$ and $R=I-\sum_{i=0}^n H_i$. The off-diagonal absolute Gram entries are $\sqrt p(1-2p)^{n-1}$ between 0 and i and $p$ between distinct positive indices. Both are at most $t$. The Gram matrix has norm at most $1+nt$ by its maximum absolute row sum. The sum of the unweighted projectors has the same nonzero eigenvalues, proving $R\ge0$.

Ignoring the relay gives independent answers, negative with probability $p$ at $Z$ and $1/2$ at $X$. The relay rays $u_\pm$ prepare the corresponding $X$ eigenstates with weight $2p(1-p)$ each, and $|0\rangle$ prepares a positive $Z$ eigenstate with weight $1-p$. The joint report laws before erasure follow by multiplication and the factor $\omega$.

| Report | Probability | Conditional answers |
|---|---:|---|
| $H_0$ | $\gamma(2p)^n$ | All wings give minus at $X$, fair signs at $Z$ |
| $H_i$ with $i\ge1$ | $\gamma(2p)^{n-1}$ | Wing i gives plus at $Z$ and a fair sign at $X$. All others give plus at $X$ and fair signs at $Z$ |

Each row has independent answers across wings. The joint cells with $R$ are obtained by subtracting these rows from the outer product table. Proving a shared-randomness model for this residual is part of the argument.

**Theorem.** Let $r=r_p$ solve

```math
r^n=(1-2pr)(1-r)^{n-1},\qquad \tfrac12\lt r\lt \tfrac23 .
```

Existence and uniqueness follow by monotonicity and evaluating at both endpoints. Throughout $0\lt t\le 1/(8n^2)$ the complete pre-erasure table admits a shared-randomness model and

```math
\boxed{C=r^n/\gamma.}
```

## The upper bound from the reports

Include private coins in each wing's variable and represent its deterministic answers in order $(Z,X)$. The measured marginals leave only one free parameter $r_i\in[0,1]$ per wing.

| List | $B=(-,-)$ | $E_0=(-,+)$ | $E_1=(+,-)$ | $G=(+,+)$ |
|---|---:|---:|---:|---:|
| Probability | $pr_i$ | $p(1-r_i)$ | $1/2-pr_i$ | $1/2-p(1-r_i)$ |

The relay has no access to settings. The deterministic answers at the indicated settings in each report therefore restrict every list capable of producing that report.

* On $H_0$, the event of all negative answers at $Z$ forces $B$ everywhere. Its observed probability is $\eta\gamma p^n$.
* On $H_i$, choose $X$ at i and $Z$ elsewhere. All negative answers force $E_1$ at i and $E_0$ elsewhere. The probability is $\eta\gamma p^{n-1}/2$.

Independence bounds each event by the available product mass, giving

```math
\eta\gamma\le\prod_i r_i,\qquad
\eta\gamma\le(1-2pr_i)\prod_{j\ne i}(1-r_j)\quad(1\le i\le n).
```

Take the geometric mean over the latter n inequalities. Bounding geometric by arithmetic means in both tests gives, for $\bar r=\sum_i r_i/n$,

```math
\eta\gamma\le\min\lbrace \bar r^n,(1-2p\bar r)(1-\bar r)^{n-1}\rbrace \le r^n .
```

This part holds for all $0\lt t\lt 1$.

## Shared randomness for the residual

Index a complete tuple of lists by $(S,T)$, the sets of wings answering minus at $Z$ and at $X$. We construct joint weights $\mu_b(S,T)$ before erasure. For $H_0$ use $T=[n]$ and arbitrary $S$, with mass $\gamma p^n$ each. For $H_i$ use arbitrary $S$ excluding i and $T$ either empty or $\lbrace i\rbrace$, with mass $\gamma p^{n-1}/2$ each.

For any $U\subseteq[n]$ and $V\subseteq\bar U$, write $M(U,V)$ for the joint probability with report $R$, testing $Z$ on $U$ with all signs negative and $X$ outside with exactly the negative set $V$. Put $j=|U|$ and $\ell=n-j$. The same cell ignoring the report has probability $p^j2^{-\ell}$.

Visit the sets $U$ in descending order of size. Remove the mass already used on this cell by strict supersets,

```math
c(U,V)=M(U,V)-\sum_{S\supsetneq U,\ T\cap\bar U=V}\mu_R(S,T).
```

For $U=[n]$ assign $c=(1-\gamma)p^n$ to $(S,T)=([n],\varnothing)$. For each proper $U$ assign $c(U,V)$ to $(S,T)=(U,U\cup V)$. This realizes the current cell and leaves completed cells unchanged.

**Nonnegativity.** For $\ell=1$, with i the remaining wing, direct subtraction gives

```math
c(U,\varnothing)=(1-\gamma)p^{n-1}(1/2-p),\qquad
c(U,\lbrace i\rbrace )=p^{n-1}\big[(1-\gamma)/2-2\gamma p\big].
```

These are nonnegative since $\gamma^{-1}\ge 1+nt\ge1+4p$ in the stated range. For $\ell\ge2$, normalize by $p^j2^{-\ell}$. The $H_0$ cell costs at most $\gamma(4p)^\ell$. Only $H_i$ with i outside $U$ can contribute, each at most $\gamma(4p)^{\ell-1}$. For each extra $Z$ negative at such an i, previously assigned residual tuples contributing here are counted in $M(U\cup\lbrace i\rbrace ,V\setminus\lbrace i\rbrace )$. That cell is already exact by induction and at most $p^{j+1}2^{1-\ell}$. A union bound therefore gives

```math
\frac{c(U,V)}{p^j2^{-\ell}}\ge
1-\gamma(4p)^\ell-\gamma\ell(4p)^{\ell-1}-2\ell p\gt 0.
```

Indeed $p\le1/(64n^4)$ and $\ell(4p)^{\ell-1}\le 8p$ for $\ell\ge2$. This completes the induction.

The cells $M$ suffice for all settings and signs. To demand positive $Z$ answers as well, use inclusion-exclusion on those sites. Each term requires a specified set of negative $Z$ answers and specified $X$ answers elsewhere, with some sites ignored. Sum over their $X$ answers in $M$. The quantum and classical probabilities are each independent of the settings at ignored wings, also jointly with the report. Thus the residual matches in full, including its total mass. Together the $\mu_b$ give one shared-randomness model.

## Independent sources attain the bound

Choose $r_i=r$ at every wing independently. Let $Q(S,T)$ be the resulting product mass and $\mu=\sum_b\mu_b$. We check $C\mu(S,T)\le Q(S,T)$ at every tuple for $C=r^n/\gamma$. The following estimates follow from the stated range of $t$.

```math
\gamma^n\ge1-n^2(t+p)\gt 4/5,\qquad
1/3\lt \frac{1-r}{1-2pr}=\left(\frac{1-r}{r}\right)^n\lt 3/5 .
```

For the first use $\gamma\ge(1-nt)(1-np)$. For the second use $1/2\lt r\lt 2/3$ and $p\lt 1/64$. In particular $C\lt 1$.

* If $S=[n]$, $H_0$ uses $B^n$ exactly to capacity. The residual uses $E_0^n$ with weight $(1-\gamma)p^n$ before scaling. It fits because $(1-\gamma)/\gamma\lt 1/4\lt (1-r)/(1-2pr)$.
* If $S$ misses just i and all sites in $S$ give $E_0$, only $H_i$ contributes. For $E_1$ at i the needed mass $C\gamma p^{n-1}/2$ equals $[p(1-r)]^{n-1}(1/2-pr)$ by the root equation. The other choice $G$ has larger capacity.
* Otherwise put $j=|S|$, $\ell=n-j$. Observing $Z$ on $S$ and $X$ elsewhere bounds $\mu(S,T)\le p^j2^{-\ell}$. Relative to this bound the product mass is at least $(1-r)^j(1-2pr)^\ell$. For $\ell\ge2$ this is at least $r^n(1-2pr)/(1-r)\ge C$. For $\ell=1$ there is at least one $B$ in $S$, giving the extra factor $r/(1-r)$ over the estimate. The result is at least $r^n r/(1-r)\ge C$ by the estimates above.

Given the tuple, the relay chooses report b with probability $C\mu_b(S,T)/Q(S,T)$ and uses the rest for failure. Its unfiltered outer law is exactly the measured product. Subtracting the successful cells leaves $1-C$ times this product in every failure cell. This proves attainment.

## The limit and the finite tests

As $t\downarrow0$, $\gamma\to1$ and $r_p\to u_n$. Thus $I_n\le u_n^n$. The roots decrease strictly with n because $(u/(1-u))^n=1/(1-u)$ at the root and $u\gt 1/2$. Hence for $n\ge3$ they are strictly below $u_2=(\sqrt5-1)/2$, the minimum of $(1+\alpha)/(1+2\sqrt\alpha)$ for $\alpha\gt 0$. That expression lower bounds the limiting nth root in [the earlier family](RARE_LIMIT.md), since its $b,f$ are at most one. The present upper bound is strictly smaller at every such n.

Taking logs gives $\log(u_n/(1-u_n))=-\log(1-u_n)/n$, so $u_n-1/2=O(1/n)$. Consequently

```math
(2^n u_n^n)^2=\frac{[4u_n(1-u_n)]^n}{1-u_n}\ \longrightarrow\ 2 .
```

The same asymptote holds along **any** sequence of finite examples in the proved range. We have $\gamma\to1$ and $0\lt r-1/2\le\log(3)/(4n)$ because the derivative of the log odds is at least four and $(r/(1-r))^n=(1-2pr)/(1-r)\lt 3$. Hence

```math
(2^n C)^2=[4r(1-r)]^n\,\frac{1-2pr}{(1-r)\gamma^2}\longrightarrow 2 .
```

Run **python3 -IBS common_command.py**. The reader uses rational arithmetic for the quantum contractions, the residual allocation and every complete probability. It brackets the algebraic root, checks the saturated tuples by their exact weights and verifies strict capacity bounds by intervals on all other tuples. A second replay at the lower decimal endpoint uses rational independent sources and checks every failure cell too.

| n | t | Strict bounds on C |
|---:|---:|---:|
| 2 | $1/10$ | $(0.46440486,0.46440487)$ |
| 2 | $1/32$ | $(0.40636082,0.40636083)$ |
| 2 | $10^{-8}$ | $(0.38196601,0.38196602)$ |
| 3 | $1/10$ | $(0.24634981,0.24634982)$ |
| 3 | $1/1000$ | $(0.18559293,0.18559294)$ |
| 3 | $10^{-8}$ | $(0.18503738,0.18503739)$ |
| 4 | $1/128$ | $(0.09418011,0.09418012)$ |
| 5 | $1/200$ | $(0.04646145,0.04646146)$ |

The direct checks include $t=1/10$ outside the sufficient range of the theorem. For three sources the limiting threshold lies in $(0.18503737,0.18503738)$. The decisive $H_0$ event has probability $\eta\gamma p^n$ and becomes extremely rare as $t$ decreases. These are exact probability statements under supplied measurements and independent preparations. They give no sample-size guarantee or physical realization on the repair law.
