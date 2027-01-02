# Can two independent sources reproduce every reading at half success?

**2a · Conditional result for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Alice and Charlie choose between two settings each. Each records a sign. Bob has no setting. He records a label or a failure. On the example below, when Bob succeeds on half the attempts, two independent classical sources can reproduce the frequencies of Bob's labels and the mean product of the two signs for each label and setting pair. **They cannot also reproduce how often each observer records a negative sign.** Shared classical randomness reproduces the complete table.

This answers the [question about biased outcomes](STAR.md#what-is-open) for two sources. [Theorem 4](STAR.md#quantum-sources) holds for the full correlations, which consist of the label frequencies and sign products. Its extension to complete tables with biased signs fails. The exact success threshold of the example is

```math
\eta^{\ast}=\frac{354150907520}{745602113393}\simeq 0.47498646.
```

Across all shared-local quantum examples with these settings and outcomes, the infimum of the thresholds is between $1/4$ and $2\sqrt5-4\simeq0.472136$. The lower bound holds without quantum theory. The upper bound comes from a family with six success labels.

[Different measurements](ASYMMETRIC.md) improve the upper bound to about 0.381966 and allow larger errors in a separate half-success test.

## What the three observers compare

The observers give each attempt an identifier before Bob can select it. Alice and Charlie draw independent settings $x,z\in\lbrace 0,1\rbrace$ independent of the sources, record signs $A,C$ and keep every attempt. Bob reports $b$. The observers match their own books by identifier. The probabilities $P(A,b,C\mid x,z)$ include the frequencies of the reports. In the target experiment a coin independent of all measurements retains Bob's report at rate $\eta$ and otherwise replaces it with $\varnothing$. In particular

```math
P_\eta(A,b,C\mid x,z)=\eta P(A,b,C\mid x,z),\qquad
P_\eta(A,\varnothing,C\mid x,z)=(1-\eta)P_A(A\mid x)P_C(C\mid z).
```

The product in the second formula holds because the outer outcomes are independent when Bob is ignored. This follows from independent quantum sources and a complete measurement at Bob.

In a **bilocal** explanation Alice and Bob share one classical variable, Charlie and Bob share another, and the two are independent. Each wing uses only its setting, its variable and private randomness. Bob may use both variables and private randomness to select the reports and failures in any way. A **shared-local** explanation allows the variables of the two sources to be correlated. These are the [two classical hypotheses](BILOCAL.md#the-three-records).

## Why a quarter always suffices

For any shared-local table with independent outer outcomes when Bob is ignored, include the private randomness at the wings in the shared variables. Write $\alpha=(A_0,A_1)$ and $\gamma=(C_0,C_1)$ for the resulting deterministic lists. Let $T_b(\alpha,\gamma)$ be the joint mass of these lists and report $b$ before erasure, and $T=\sum_bT_b$. For any $x,z$ the event that these lists occur implies the two particular readings $\alpha_x,\gamma_z$. Thus

```math
T(\alpha,\gamma)
\le \min_{x,z}P_A(\alpha_x\mid x)P_C(\gamma_z\mid z)
=u_\alpha v_\gamma ,
\qquad
u_\alpha=\min_x P_A(\alpha_x\mid x),\quad
v_\gamma=\min_z P_C(\gamma_z\mid z).
```

Construct an independent prior for Alice's list. If the two probabilities of a negative sign are $a_0,a_1$, the possible masses on $(-,-)$ run from $\max(0,a_0+a_1-1)$ to $\min(a_0,a_1)$. This mass fixes the other three. Each list attains its maximum $u_\alpha$ at one of the two ends. The average $p$ of the two endpoint laws therefore has $p_\alpha\ge u_\alpha/2$. Charlie can use the corresponding average $q$.

For $\eta\le1/4$ the independent priors satisfy $p_\alpha q_\gamma\ge\eta T(\alpha,\gamma)$. Whenever this inequality holds, Bob can report $b$ with probability

```math
\frac{\eta T_b(\alpha,\gamma)}{p_\alpha q_\gamma}
```

on the support of the priors and fail otherwise. This reproduces every success. The priors reproduce both outer marginals independently, so subtracting the successes leaves exactly the required failures. The same proof gives $2^{-n}$ for $n$ binary wings with two settings each, provided the wings are jointly independent when the relay is ignored.

## A quantum preparation with a rare flag

The first source sends Alice and Bob an active flag with probability $f$. On active trials it sends them the pair below. On inactive trials Alice records $+$ at both settings. Charlie's source always sends an independent copy of the pair to Charlie and Bob. A classical flag alongside the pair can equivalently be implemented by an orthogonal inactive level at both ends of the first source.

```math
0<t\le 1/10,\quad 1/2\le k\le 2/3,\qquad
f=t^2,\quad p=\frac{t^2}{1+t^2},\qquad
\lvert\psi\rangle=\frac{\lvert00\rangle+t\lvert11\rangle}{\sqrt{1+t^2}}.
```

With the Pauli matrices $Z,X$, Alice's active observable is $cZ+(-1)^x sX$ and Charlie's is $dZ+(-1)^z hX$, where

```math
(c,s)=\frac{(1-k^2t^2,\,2kt)}{1+k^2t^2},
\qquad
(d,h)=\frac{(1-t^2,\,2t)}{1+t^2}.
```

Bob reads the flag. On inactive trials he measures $Z$ on his half of Charlie's pair and reports $(I,i)$, where $i=0$ denotes a positive outcome and $i=1$ a negative outcome. On active trials he first measures $X$ on that half. He calls a negative outcome command $j=0$ and a positive outcome command $j=1$. He then measures $Z$ for command zero or $X$ for command one on his half of Alice's pair and reports $(j,i)$ using the same outcome convention for $i$. This sequence is one measurement with no external setting.

The useful feature is that **on a retained active report a negative sign at Charlie requires $z=j$**. In fact the negative eigenvector of Charlie's observable is proportional to $-(-1)^zt\lvert0\rangle+\lvert1\rangle$. Contracting it against the pair gives Bob a vector proportional to $-(-1)^z\lvert0\rangle+\lvert1\rangle$. These two possible vectors are orthogonal.

### All six reports

Write $e=(1-c)/2$, $m=e+pc$, $n=2p(1-p)$ and $\Delta=s\sqrt{p(1-p)}$. Alice's unconditional negative probability is $fm$, Charlie's is $n$, each at either setting. Put $w_0=1-p,\ w_1=p$. The table gives the probability of each report before erasure and the two negative probabilities given that report. Read each row for $i=0,1$.

| Report | Probability | Alice at $x$ | Charlie at $z$ |
|---|---:|---:|---:|
| $(I,i)$ | $(1-f)w_i$ | $0$ | $p+i d$ |
| $(0,i)$ | $fw_i/2$ | $e+i c$ | $2n 1_{\lbrace z=0\rbrace}$ |
| $(1,i)$ | $f/4$ | $m-(-1)^{x+i}\Delta$ | $2n 1_{\lbrace z=1\rbrace}$ |

A $Z$ result at Bob leaves the other end in the corresponding basis vector. An $X$ result of sign $(-1)^i$ leaves the other end in $\sqrt{1-p}\lvert0\rangle+(-1)^i\sqrt p\lvert1\rangle$. Evaluating the two observables gives the entries. Conditional on each report, the two sign laws multiply. Hence the complete table is shared-local. The three parties can first draw the report together and then draw the two lists independently given that report, with the indicated marginals.

## The exact threshold

Define

```math
K_0=\frac{pc}{m}=\frac{1-k^2t^2}{1+k^2},\qquad
K_1=\frac{\Delta}{m}=\frac{2k}{1+k^2},\qquad
K_2=\frac{(1-f)pd}{n}=\frac{(1-t^2)^2}{2}.
```

Put $R=K_0+K_1$, $r^{\ast}=K_0/R$ and $U(r)=1-fm(2-r)$. The complete erased table is bilocal exactly for

```math
0\le\eta\le\eta^{\ast}=\frac{1}{R+K_2/U(r^{\ast})}.
```

### Three constraints from the recorded signs

In a bilocal model denote by $B$ the list negative at both settings, by $E_j$ the list negative only at setting $j$, and by $G$ the list positive at both. The two observed outer marginals, including failures, force the respective priors in order $(B,E_0,E_1,G)$ to be

```math
P=(fm r,\,fm(1-r),\,fm(1-r),\,U(r)),\qquad
Q=(n-y,\,y,\,y,\,1-n-y)
```

for some $0\le r\le1$ and $0\le y\le n$. There is no assumption that a classical source carries the flag of the quantum preparation.

* On report $(0,1)$ and a negative sign at Charlie's setting zero, Charlie's list is $E_0$ by the zero at setting one. Alice is negative with probability $1-e$ at each setting in this group. At least $1-2e=c$ of its mass requires list $B$.
* On report $(1,1)$ and a negative sign at Charlie's setting one, Charlie's list is $E_1$. The difference of Alice's two negative probabilities is $2\Delta$. At least this fraction requires $E_0$ at Alice.
* Report $(I,1)$ forces $G$ at Alice. Charlie's negative probability at each setting is $1-p$, so at least $1-2p=d$ of its mass requires $B$ at Charlie.

All three statements compare the same group of hidden instructions across settings because the settings are independent and Bob has no setting. Multiplying by the group probabilities and using independence of the two priors gives

```math
fm r\,y\ge\eta f n p c,\qquad
fm(1-r)y\ge\eta f n\Delta,\qquad
U(r)(n-y)\ge\eta(1-f)p d .
```

For $\eta>0$ we have $0<r<1$. Adding the bounds on $y/n$ and $(n-y)/n$ yields

```math
1\ge \eta\left[\max\left(\frac{K_0}{r},\frac{K_1}{1-r}\right)+\frac{K_2}{U(r)}\right].
```

The bracket decreases up to $r^{\ast}$. Above $r^{\ast}$ its derivative is $K_1/(1-r)^2-K_2fm/U(r)^2>0$, since $K_1\ge4/5$, $K_2\le1/2$, $fm<1/100$ and $U(r)>0.98$. This proves the upper bound.

### A bilocal model at equality

Use the priors above with $r=r^{\ast}$ and $y=\eta^{\ast} nR$. They are probability laws since $\eta^{\ast}R<1$. Construct shared masses $T_b$ using the six reports. For each report draw the two lists independently with the stated conditional negative probabilities. Choose the **lower** endpoint for the mass of $B$ in the coupling of each list, except at Alice on command one, where we choose the **upper** endpoint.

For clarity, averaging Alice's lists over $i$ within the two active commands gives the two laws

```math
D_0=(pc,e,e,1-m-e),\qquad
D_1=(m-\Delta,\Delta,\Delta,1-m-\Delta).
```

Charlie's list on command $j$ is $E_j$ with probability $2n$ and $G$ otherwise. Averaging Charlie's lists on the inactive reports gives $(pd,p,p,1-n-p)$. Write $T_{\alpha,\gamma}$ for the mass summed over all reports. Its columns are

```math
T_{\alpha,B}=(1-f)pd\,1_{\lbrace \alpha=G\rbrace},\qquad
T_{\alpha,E_j}=(1-f)p\,1_{\lbrace \alpha=G\rbrace}+fnD_j(\alpha),
```

```math
T_{\alpha,G}=(1-f)(1-n-p)\,1_{\lbrace \alpha=G\rbrace}+f(1/2-n)(D_0(\alpha)+D_1(\alpha)).
```

We check $P_\alpha Q_\gamma\ge\eta^{\ast} T_{\alpha,\gamma}$ everywhere. On the given parameter range $R>1.5$, since $(1+2k)/(1+k^2)\ge1.6$ and $k^2t^2/(1+k^2)<0.01$. Also $n<0.02$. Write $U=U(r^{\ast})$.

* Column $B$ has equality at $G$ by the definition of $\eta^{\ast}$.
* On the first three Alice lists, $R P_\alpha\ge f D_j(\alpha)$ for either command. Indeed $pc\ge m-\Delta$ and $\Delta\ge e$ follow from $R\ge1$. This proves both $E_j$ columns there. At $G$ use $UR>1\ge(1-f)p/n+f$.
* For column $G$ and the first three lists use the same bounds and $Q_G=1-n-y\ge\eta^{\ast}R(1-2n)$, since their difference is $(1-n)(1-\eta^{\ast}R)$. Finally $UQ_G>0.98\cdot0.96>\eta^{\ast}$ covers the last entry.

Bob can therefore select the reports from independent lists by the rule in [the quarter bound](#why-a-quarter-always-suffices), with the exact failure law. This also works at every smaller rate.

## A rational example and a limit

At $t=1/10,\ k=5/8$, both pairs have amplitudes $(10,1)/\sqrt{101}$, the active fraction is $1/100$, and the axes at setting zero are $(255,32)/257$ and $(99,20)/101$ in the $(Z,X)$ plane. Here

```math
(K_0,K_1,K_2)=(255/356,\,320/356,\,9801/20000),\qquad r^{\ast}=51/115 .
```

These give the rational threshold above. At $k=(\sqrt5-1)/2$ and $t\downarrow0$, $R$ tends to $(1+\sqrt5)/2$, $U$ tends to one and $K_2$ tends to $1/2$. This gives the stated upper bound on the universal rate. The limiting experiment at $t=0$ has no active reports. The bound uses positive $t$.

## How much can the probabilities change?

The two zeros in the active reports can be replaced by explicit penalties. All quantities below are **population probabilities**. They include the chance of the label and use every attempt. For a proposed table write $b_0=(0,1)$, $b_1=(1,1)$, $b_I=(I,1)$ and

```math
J^\pm_{xz}(b)=\Pr(A=\pm1,b,C=-1\mid x,z),\qquad
D^\pm_z(b)=\Pr(b,C=\pm1\mid z).
```

Put $a=\Pr(A=-1\mid x=0)$ and $n_z=\Pr(C=-1\mid z)$, including relay failures. For each marginal use setting zero at the other wing. A bilocal table is independent of that choice. Define

```math
L_0=J^-_{00}(b_0)-J^+_{10}(b_0)-D_1^{-}(b_0),\qquad
L_1=J^-_{01}(b_1)-J^-_{11}(b_1)-D^-_0(b_1),\qquad
L_I=D^-_0(b_I)-D^+_1(b_I).
```

Every bilocal table satisfies the following inequality, with $[v]_{+}=\max(0,v)$.

```math
[L_0]_{+} + [L_1]_{+}\le a\left(\max(n_0,n_1)-[L_I]_{+}\right).
```

**Proof.** On report $b_0$ and Charlie negative at zero, subtracting the mass with Alice positive at one from the mass with Alice negative at zero leaves a lower bound on the mass with Alice's list $B$. Subtracting $D_1^{-}(b_0)$ removes an upper bound on the part where Charlie is also negative at one. Thus $\max(0,L_0)$ is at most $P_B Q_{E_0}$ for the independent priors. For $b_1$ the difference of Alice's two negative masses bounds her list $E_0$ from below. The penalty for Charlie negative at zero gives $\max(0,L_1)\le P_{E_0} Q_{E_1}$. The inactive label gives $Q_B\ge\max(0,L_I)$ by the same subtraction across Charlie's settings. Use $Q_{E_j}=n_j-Q_B$ and $P_B+P_{E_0}=a$. This argument uses no assumptions on the labels beyond the bilocal model.

At the rational example with $\eta=1/2$, the left side exceeds the right by

```math
g=\frac{fm n}{2}(R+K_2-2)=\frac{187289}{1323936785000}>1.41\cdot10^{-7}.
```

Suppose each of the eleven event probabilities used in $L_0,L_1,L_I,a,n_0,n_1$ differs from its target by at most $\tau=2\cdot10^{-8}$ in absolute value. The left side drops by at most $6\tau$. The right side is at most $(fm+\tau)(n(1-K_2/2)+3\tau)$. The total possible decrease of the gap is bounded by

```math
\tau\bigl(6+3fm+n(1-K_2/2)+3\tau\bigr)<1.21\cdot10^{-7}<g.
```

These errors therefore preserve the exclusion. They are tolerances on the indicated probabilities themselves, including the marginal sums. A test on finite samples would need simultaneous uncertainty bounds on those probabilities.

## Checks and scope

Run `python3 -IBS flags.py` in this directory. The [exact check](flags.py) computes the joint readings from the quantum projectors, verifies the conditional table, checks the three necessary inequalities at equality and reconstructs every probability including failures at the threshold and at one quarter. It also checks the gap and error allowance at half success.

The preparation, the choice independence and the measuring apparatus are supplied. The physical trial asked for in PC-011629 and a realization on the reference repair law remain open.
