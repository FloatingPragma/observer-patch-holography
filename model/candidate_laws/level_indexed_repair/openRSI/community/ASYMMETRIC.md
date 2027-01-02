# When the two settings have different negative rates

**2a · Conditional result for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Alice records a negative sign with probability 1/30 at her first setting and 1/6 at her second. At either setting Charlie records a negative sign with probability $5/34$. Bob keeps one of six reports or records a failure. For this quantum example, two independent classical sources can reproduce the complete table exactly up to a relay success rate of

```math
\eta^{\ast}=\frac{6125}{13584}\simeq0.450898.
```

At half success the exclusion survives absolute errors of $0.00008$ on twelve event probabilities. This is a statement about probabilities. No sample size or confidence guarantee is assumed.

Allow Charlie's negative rates to differ as well. A second family has thresholds tending to $(3-\sqrt5)/2\simeq0.381966$. With [the quarter bound](FLAGS.md#why-a-quarter-always-suffices), the infimum over shared-local quantum examples with two binary settings per wing therefore lies in

```math
\left[\frac14,\frac{3-\sqrt5}{2}\right].
```

The two families use the [flag experiment](FLAGS.md) with different measurements. Every success report gives a product law for the two signs, so shared randomness reproduces the entire table. [Theorem 4](STAR.md#quantum-sources) applies to the full correlations. At half success it is the extra information in the individual signs alongside Bob's reports that excludes the independent classical sources.

## Reports and probabilities

Match Alice's, Bob's and Charlie's records by an identifier assigned before the trial. Alice and Charlie choose independent bits $x,z$, independent also of the sources. They record signs $A,C$. Bob has no setting. In the target, independently erase his report with probability $1-\eta$. Keep the trial, with a failure label. As in [the two-source test](BILOCAL.md#the-three-records), a bilocal rival has two independent classical variables, one shared between Alice and Bob and the other between Bob and Charlie. Bob may select reports and failures using both variables, and each laboratory has private randomness.

The quantum pair at each active source is

```math
\lvert\psi\rangle=\frac{\lvert00\rangle+t\lvert11\rangle}{\sqrt{1+t^2}},
\qquad p=\frac{t^2}{1+t^2},\qquad L=p(1-p).
```

Alice's source sends this pair to Alice and Bob with an active flag of probability $f$. Otherwise it sends an inactive flag and Alice returns $+$ at both settings. Charlie's source always sends the pair to Charlie and Bob, independently of the first source. Use the Pauli matrices $Z,X$. On active trials Alice measures $Z$ at zero and $X$ at one. Charlie measures

```math
\frac{(1-v_z^2)Z+(-1)^z 2v_z X}{1+v_z^2},\qquad
e_z=\frac{v_z^2}{1+v_z^2}.
```

Write $a=\Pr(A=-1\mid x=0)=fp$, $g=\Pr(A=+1\mid x=1)=1-f/2$ and $n_z=\Pr(C=-1\mid z)=p+(1-2p)e_z$. These are over all attempts.

**Inactive flag.** Bob measures $Z$ on Charlie's half at the relay and reports $(I,i)$, where $i=0,1$ for a positive or negative result. The label probabilities before erasure are $(1-f)(1-p)$ and $(1-f)p$. Charlie's negative probabilities at setting $z$ are $e_z$ and $1-e_z$, respectively.

**Active flag.** Bob measures his half of Charlie's pair first, giving a bit $j$ called the command. The choice of this measurement is specified below for each family. Put

```math
w_j=\Pr(j\mid\mathrm{active}),\qquad
N_{jz}=\Pr(j,C=-1\mid\mathrm{active},z).
```

Given the command, Bob measures his half of Alice's pair. He reports $(j,1)$ on the projection onto the following vector and $(j,0)$ on its complement.

```math
\frac{(-1)^{1-j}t\lvert0\rangle+\lvert1\rangle}{\sqrt{1+t^2}}.
```

The projection leaves Alice in the $X$ eigenvector of sign $(-1)^{1-j}$. It occurs with probability $2L$ given the command. Subtracting its contribution from Alice's active marginal gives the other outcome. The four active labels have the following probabilities and conditional readings.

| Label | Probability | Alice negative at zero | Alice negative at one | Charlie negative at $z$ |
|---|---:|---:|---:|---:|
| $(j,1)$ | $2L f w_j$ | $1/2$ | $1-j$ | $N_{jz}/w_j$ |
| $(j,0)$ | $(1-2L)f w_j$ | $p^2/(1-2L)$ | $1/2-(-1)^j L/(1-2L)$ | $N_{jz}/w_j$ |

Bob acts only at the relay. The two end probabilities multiply given each report, since the second projection acts on a separate pair and the command is in the report. A shared-local model can draw the report and then independent answer lists for the two wings given that report. Erasure multiplies every success probability by $\eta$ and leaves a failure of probability $1-\eta$ with independent signs at the unconditional outer marginals.

## What the individual signs constrain

Write $B,E_0,E_1,G$ for the four lists of potential signs in this order. List $B$ is always negative, $E_j$ is negative only at $j$, and $G$ is always positive. Private randomness can be included in the source variables, so a bilocal model gives the lists independent priors $P,Q$ at Alice and Charlie. No assumption about a classical flag is needed.

Take the [three contrasts](FLAGS.md#how-much-can-the-probabilities-change) with a smaller penalty for a negative sign at the opposite setting. Write $b_0=(0,1)$, $b_1=(1,1)$, $b_I=(I,1)$. Let $J^\pm_{xz}(b)=\Pr(A=\pm1,b,C=-1\mid x,z)$ including the probability of the report. Define

```math
S_0=J^-_{00}(b_0)-J^+_{10}(b_0)-J^-_{01}(b_0),\qquad
S_1=J^-_{01}(b_1)-J^-_{11}(b_1)-J^-_{00}(b_1),
```

```math
S_I=\Pr(A=+1,b_I,C=-1\mid 1,0)-\Pr(A=+1,b_I,C=+1\mid 1,1).
```

The following bounds apply to any bilocal table on this menu.

```math
S_0\le P_B Q_{E_0},\qquad S_1\le P_{E_0}Q_{E_1},\qquad S_I\le g Q_B.
```

For $b_0$, the difference of the first two terms lower bounds the mass with Alice's list $B$ and Charlie negative at zero. For $b_1$, the corresponding difference lower bounds the mass with Alice's list $E_0$ and Charlie negative at one. Both Alice lists are negative at zero. Thus the last term in each contrast suffices to remove every case in that group where Charlie is also negative at the other setting. The inactive contrast bounds the mass with Alice positive at one and Charlie's list $B$ from below. The settings are independent of the lists and Bob's choice, so each subtraction uses one group of instructions.

On the target the contrasts are

```math
S_j=\eta f L (N_{jj}-N_{j,1-j}),\qquad S_I=\eta W,\qquad
W=(1-f)p(1-e_0-e_1).
```

Here $N_{j,1-j}$ uses the opposite setting. In the exact target both inactive reports force $G$ at Alice, so we can strengthen the last inequality to $S_I\le P_G Q_B$. With $r=P_B/a$, the two priors have the form

```math
P=(ar,a(1-r),1-g-ar,U(r)),\qquad U(r)=g-a(1-r),
```

```math
Q=(q,n_0-q,n_1-q,1-n_0-n_1+q),\qquad q=Q_B.
```

## Equal negative rates at Charlie

Take $0<t\le1/3$, $0<f\le1/3$ and $3/4\le k\le1$. Use $v_0=v_1=kt$ and write $n=n_0=n_1$, $e=e_0=e_1$. Bob measures $X$ on Charlie's half, calling minus command zero and plus command one. The unnormalized vectors at Bob for a negative reading at Charlie are proportional to $(-(-1)^zk,1)$. Thus

```math
w_j=\tfrac12,\qquad N_{jz}=\tfrac n2(1+(-1)^{j+z}d),\qquad d=\frac{2k}{1+k^2}.
```

Put

```math
R=2(1-p)d,\qquad K=W/n=\frac{(1-f)(1-k^2t^2)}{1+k^2}.
```

The exact critical success rate is

```math
\eta^{\ast}=\frac{1}{R+K/U(1/2)} .
```

For necessity take $\eta>0$. Both active contrasts are positive, so $0<r<1$. Bound $(n-q)/n$ from the two active contrasts and $q/n$ from the inactive one. Adding gives

```math
1\ge\eta\left[\frac{R}{2\min(r,1-r)}+\frac{K}{U(r)}\right].
```

The bracket decreases up to $1/2$. Its derivative above $1/2$ is $R/(2(1-r)^2)-Ka/U(r)^2>0$, since $R\ge1.728$, $a\le1/30$, $K\le1$ and $U(r)\ge4/5$. This proves the upper bound.

### Attaining all the probabilities

Take $\eta=\eta^{\ast}$, $r=1/2$, $U=U(1/2)$ and $q=\eta W/U$. Thus $Q_{E_j}=\eta nR$. These are probability laws. We construct shared masses $T_b(\alpha,\gamma)$ on pairs of lists and labels before erasure. To obtain the bilocal model it suffices to show

```math
P_\alpha Q_\gamma\ge\eta T_{\alpha,\gamma},\qquad
T_{\alpha,\gamma}=\sum_b T_b(\alpha,\gamma).
```

Indeed, on a supported pair Bob reports $b$ with probability $\eta T_b(\alpha,\gamma)/(P_\alpha Q_\gamma)$ and otherwise fails. Subtracting the successes from the independent outer law gives every required failure. This applies at all smaller rates as well.

For negative probabilities $u,v$ the allowed mass of $B$ runs from $\max(0,u+v-1)$ to $\min(u,v)$. This fixes the other three masses by subtraction. Use the following choices given the report.

* On inactive reports Alice has list $G$. Choose the lower endpoint for Charlie. Averaging over $i$ gives $(p(1-2e),e,e,1-n-e)$ at Charlie.
* On the active reports choose the lower endpoint for Alice for command zero, the upper endpoint for command one. Using the table above, the two laws averaged over $i$ within the command are

```math
D_0=(L,p^2,1/2-L,1/2-p^2),\qquad
D_1=(p^2,L,1/2-p^2,1/2-L).
```

* At Charlie given command $j$, choose the upper endpoint when Alice's list differs from $G$. This assigns $n(1-d)$ to $B$, $2nd$ to $E_j$ and the rest to $G$. When Alice has $G$, choose the lower endpoint. This assigns zero to $B$ and $n(1+(-1)^{j+z}d)$ to $E_z$. Both choices give the same two Charlie marginals, so his reading remains independent of Alice's given the report.

To check the products, $n\le2p(1-p)\le0.18$, $d\ge0.96$, $K\ge8/27$, $U\ge49/60$ and $\eta<1/2$. The last inequality follows from $R+K>2$.

1. **Column $B$.** At Alice's $G$ the product equals $\eta W$. On the other three lists the required mass is $\eta P_\alpha n(1-d)$, since $P_\alpha=f(D_0(\alpha)+D_1(\alpha))/2$ there. This fits because $q/(\eta n)=K/U>1-d$.
2. **Column $E_j$.** For $\alpha\ne G$ the required mass is $\eta f n d D_j(\alpha)$. It suffices that $2(1-p)P_\alpha\ge f D_j(\alpha)$. On $B,E_0$ this uses $L\ge p^2$. On $E_1$ it uses $(1-p)^2\ge1/2-p^2$. At $G$ the shared mass is at most $(1-f)e+fn/2\le n$ since $e\le n$ and $D_j(G)\le1/2$. Here $UR>1$ suffices.
3. **Column $G$.** For $\alpha\ne G$ the shared mass is $P_\alpha(1-n(1+d))$. The product suffices since $Q_G\ge1-2n>1/2$. Finally $UQ_G\ge(49/60)(1-0.36)>1/2$ covers the last cell.

At $t=f=1/3,\ k=3/4$, Charlie measures $(15Z\pm8X)/17$. Here $R=216/125$, $K=2/5$, $U=49/60$, giving the threshold in the introduction. In the limit $t,f\downarrow0$, the denominator tends to $(1+4k)/(1+k^2)$. Its maximum is at $k=(\sqrt{17}-1)/4$. This gives limiting rate $(\sqrt{17}-1)/8$ within this family.

### An error allowance at half success

For any bilocal table with $g>0$, sum the first two contrast bounds, use $P_B+P_{E_0}=a$ and $Q_{E_j}=n_j-q$, then use $q\ge S_I/g$. This yields

```math
S_0+S_1\le a\left(\max(n_0,n_1)-S_I/g\right).
```

At the rational example with $\eta=1/2$ we have $a=1/30$, $g=5/6$, $n=5/34$, $S_0+S_1=9/2125$ and $S_I=1/34$. The gap is $13/25500$. Allow absolute error at most $\tau=8\cdot10^{-5}$ on each of the eight joint probabilities in the three contrasts and on $a,g,n_0,n_1$. Read each marginal with the other setting fixed at zero. The remaining gap is at least

```math
\frac9{2125}-6\tau
-\left(\frac1{30}+\tau\right)
\left(\frac5{34}+\tau-\frac{1/34-2\tau}{5/6+\tau}\right)>0.000011.
```

This test uses the weaker inactive constraint, so it allows errors in the perfect positive reading on inactive trials. The bound concerns the twelve probabilities themselves. A sample test would need simultaneous uncertainty bounds on them.

## Unequal negative rates at Charlie

Take $0<k<1/2$, $f=t=k^2$, $v_0=kt$ and $v_1=t/k$. On the active flag Bob measures in the basis proportional to $(-k,1)$ and $(1,k)$ on Charlie's half and calls the respective results zero and one. Conditional on Charlie negative these are precisely the two possible directions, since the vectors are proportional to $(-v_0,t)$ and $(v_1,t)$. Hence

```math
w_0=\frac{(1-p)k^2+p}{1+k^2},\qquad w_1=1-w_0,\qquad
N_{jz}=n_z\,1_{\lbrace j=z\rbrace} .
```

### The upper limit

From the three constraints, $q\ge\eta W$ and $P_B+P_{E_0}=fp$. Thus for $\eta>0$,

```math
1\ge\frac{\eta(1-p)}{1-\eta W/n_0}+\frac{\eta(1-p)}{1-\eta W/n_1}.
```

The denominators must be positive because each active contrast is positive. As $k\downarrow0$, we have $p\sim k^4$, $n_0\sim k^4$, $n_1\sim k^2$, $W\sim k^4$. Consequently any fixed rate with $\eta/(1-\eta)+\eta>1$ is excluded for sufficiently small $k$. The rate one is excluded as well. The smaller root of the equality is $\rho=(3-\sqrt5)/2$.

### Every fixed rate below the limit fits eventually

Fix $0<\eta<\rho$ and take $r=1-\rho$, $q=\eta W/U(r)$ in the priors above. They are probability laws for small enough $k$. Keep the same shared choices for Alice and the inactive reports, using Charlie's two individual $e_z$ in place of $e$. On the two inactive labels the respective probabilities of list $E_j$ are $e_j$ and $e_{1-j}$. On an active command, Charlie's only lists are $E_j$ and $G$. This gives the shared masses

```math
T_{\alpha,B}=W\,1_{\lbrace \alpha=G\rbrace},\qquad
T_{\alpha,E_j}=(1-f)((1-p)e_j+p e_{1-j})\,1_{\lbrace \alpha=G\rbrace}+fn_jD_j(\alpha),
```

```math
T_{\alpha,G}=(1-f)(1-p)(1-e_0-e_1)\,1_{\lbrace \alpha=G\rbrace}
 +f\sum_{j=0}^1(w_j-n_j)D_j(\alpha).
```

The product condition for column $B$ holds with equality at $G$. For the other three columns divide $\eta T_{\alpha,\gamma}$ by $P_\alpha Q_\gamma$. The limits are

| Alice's list | $E_0$ | $E_1$ | $G$ |
|---|---:|---:|---:|
| $B$ | $\eta/(r(1-\eta))$ | $0$ | $0$ |
| $E_0$ | $0$ | $\eta/(1-r)$ | $\eta/(1-r)$ |
| $E_1$ | $\eta/(1-\eta)$ | $\eta$ | $\eta$ |
| $G$ | $0$ | $\eta$ | $\eta$ |

For example $Q_{E_0}/n_0\to1-\eta$ and $Q_{E_1}/n_1\to1$, while $w_0\to0$ and $e_1/n_1\to1$. Together with the two explicit $D_j$ these give each entry. All entries are strictly below one since $r^2=1-r=\rho$ and $\eta<\rho$. This proves the lower limit, so the thresholds converge to $\rho$. No limiting trial with a zero probability of the active flag is used.

## Checks and scope

Run `python3 -IBS asymmetric.py` here. The [rational check](asymmetric.py) uses [the flag reader](flags.py) to contract the projectors, tests all joint readings and failures for the attaining models, and verifies the perturbation bound. At $k=1/50$ and $1/100$ in the unequal family it verifies a product model at $0.381$ and exclusion at $0.383$. The limit proofs are analytic.

The quantum apparatus, source independence, matched identifiers and setting independence are supplied. No physical trial or realization of these readings in the reference repair law is inferred.
