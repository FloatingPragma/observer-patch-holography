# When do three runs attain the sharper bound?

**PC-005056.** Consider $w=0^m1^n0^\ell$ with all three lengths positive. Use the [two-wait bound](WAITS.md) and put
$$
 e_0=\mathbf 1_{\ell>m},\qquad N=m+n+e_0,\qquad g=N-d,\qquad
 k=m+1-g,\qquad u=n+e_0-g,\qquad
 R=\max\left(1,\left\lfloor\frac{\max(k,u)}{g}\right\rfloor\right).
$$
Here $N$ is deterministic complexity. Assume **$1\le d<N$**. The best probability $P_d(w)$ equals $c_R=(R/(R+1))^{R+1}$ if and only if **at least one** condition in the applicable row holds. Otherwise it is strictly less than $c_R$. A negative state count cannot satisfy a test.

| Terminal run | First condition | Second condition | Third condition |
|---|---|---|---|
| $\ell\le m$ | $u\ge Rg$ | $k\ge Rg$ and $\ell<k$ | $k-1\ge R(g+1)$ |
| $\ell>m$ | $k\ge Rg$ | $u\ge Rg$ and $\ell=m+1$ | $u-1\ge Rg$ |

For $d<N\le 2d$ this also decides equality with the [single tick at N](README.md). If $R<\lfloor d/g\rfloor$, even $c_R$ is strictly below that benchmark. For $N>2d$ the table always gives a strict bound below a quarter, leaving the comparison with the exact tick probability open there. Interchange the two output symbols freely.

The proof below covers $g\ge2$ and $R\ge2$. The [quarter case](QUARTER.md) handles $g\ge2$, $R=1$, and the [single-deficit proof](SINGLE.md) handles $g=1$. In the last case the original benchmark $c_d$ is attained exactly for $n=1$ and $\ell<m$.

For example, with twelve states and $m=n=7$ the answer is $c_3=81/256$ for $\ell=5$ and strictly less for $\ell=6$. With the same twelve states and $m=6,n=7$ the answer is $c_3$ for $\ell=7$ and strictly less for $\ell=8$. In each pair the two words have the same complexity and differ by a single terminal zero.

## Devices attaining the bound

A clock with D states and target $D+h$ uses the [successive blocks](README.md#attaining-the-value) of length h. In each construction below $Rh\le D<(R+1)h$, so the clock has R such blocks and exits at its target with probability $c_R$. It cannot exit before use D. The exit edge can have any specified bit and destination. Each additional deterministic output costs one state, and permanent zero costs one state.

For $\ell\le m$ the three constructions in table order are as follows.

1. Emit m fixed zeros. Use u states to exit at use n of the clock, emitting 1 throughout, including on exit. Return to the beginning for the last $\ell$ zeros.
2. Use k states to emit the first 1 on use $m+1$. Emit $n-1$ more fixed ones, then restart the clock. The first $k-1$ zeros are certain.
3. Use $k-1$ states for the first 1 at $m+1$. Emit $n-1$ more fixed ones and enter permanent zero. The gap h for this clock is $g+1$.

For $\ell>m$ use these constructions.

1. Use k states for the first 1 at $m+1$, followed by $n-1$ fixed ones and permanent zero.
2. Emit m fixed zeros. Use u states for the first 0 after n ones, at clock use $n+1$. The exit emits that zero. Return to the beginning for m more zeros.
3. Emit m fixed zeros, use $u-1$ states to exit on clock use n emitting only ones, and enter permanent zero.

In every case the counts sum to d, and hitting the target suffices. The bound for $g=1$ is proved in [the single-deficit argument](SINGLE.md), independently of these constructions.

## Necessity

Assume here $g\ge2$ and $R\ge2$. Write $c=c_R>1/4$ and suppose a fixed device attains c. Such an optimizer exists whenever the maximum equals c by compactness and continuity. Throughout, H and B denote the maxima over starts **of this same device** for $1^{n-1}0^\ell$ and $1^n0^\ell$, respectively. Thus $H\ge B\ge c$.

We use the [two-wait proof](WAITS.md#one-common-bit-and-a-terminal-silence) at equality. Its last-departure estimates apply to zero entries too. As in [the restriction to productive states](CUTS.md#conditioning-on-the-first-stop), retain only outside states with a positive path to a stop of the kind being considered. Every such state has a simple path to that stop. Return series converge since the probability of staying within the retained non-exit matrix for its dimension in steps is uniformly below one. This leaves exactly the same paths to that stop, including each final edge. The determinant and [weighted estimate](WEIGHTED.md) therefore apply on each positive-weight path. Nonstopping trajectories give no success.

In particular, if at most D outside states remain and the target exceeds D by at least h, the conditional target probability is at most
$$
 c_{\max(1,\lfloor D/h\rfloor)}.
$$
This is strictly below c when $D<Rh$. With no outside states there is no such exit path.

### If $H>1/2$

Use the $n-1+e_0$ selected states of the two-wait proof. Stop upon entering them by zeros or on the first 1, with immediate entrance allowed. The number outside is k. Every entrance costs at most $1/4<c$, including one to the reserved silence state when $e_0=1$. Each first-1 path has target $m+1=k+g$. Thus $k\ge Rg$ is necessary. This already handles $\ell>m$.

For $\ell\le m$ consider $\ell\ge k$, the outstanding case. The continuation after a correctly timed first 1 costs at most H. Equality forces $H=1$ and certainty of that continuation on every successful first-1 history of positive probability. In particular some state y emits $\ell$ zeros with certainty after the prescribed ones. All $n-1$ selected states begin with a certain 1, so y lies outside. From y a positive path to a first 1 before entrance would have a simple such path within k uses, impossible. Remove y from that timing calculation. There are now at most $k-1$ states for the same target, of excess at least $g+1$. Thus $k-1\ge R(g+1)$.

### If $H\le1/2$

For each $1\le j\le m$ select a state s maximizing the suffix probability for $0^j1^n0^\ell$. Each maximum is at least c, so
$$
 q=P_s(0)\ge c/B,\qquad P_s(0^j1)\ge c/H>1/2.
$$
The m states are distinct. In a trial attaining B stop at the first 0 or upon entering the selected set by ones. There are u outside states.

For $\ell\le m$ suppose $u<Rg$. On a first-0 path the target $n+1$ has excess at least g, so its conditional probability is strictly below $c\le B$. At entrance the target n has excess at least g too. The [entrance bound](WAITS.md#entrance-estimate) with index $R-1$ gives at most
$$
 f_{R-1}(q)\le c_{R-1}/q<B .
$$
This includes an immediate start inside. Averaging contradicts the definition of B.

For $\ell>m$, every entrance costs strictly less than B, even at equality. Indeed the two-wait proof bounds it by a convex combination of $1-q\le1-c/B<B$ and $(1-c/H)/2<1/4$. The first-0 target is $n+1=u+g$. Thus $u\ge Rg$, $B=c$, and a correctly timed first 0 before entrance must be followed with certainty by another $\ell-1$ zeros. This settles $\ell=m+1$.

If $\ell\ge m+2$, some destination y of that first 0 therefore emits at least $m+1$ zeros with certainty. Every selected state can emit a 1 by then. Thus y lies outside, with a certain 0 on its next use. Stop the outside timing calculation also upon entering y by ones. A first 0 before entering y still needs time $n+1$. Entrance to y needs time n, because the next bit is certainly 0. Starting at y fails immediately. Both targets have excess at least g over the remaining $u-1$ states. If $u-1<Rg$, both kinds cost strictly less than c. Entrances into the original selected set before y still cost strictly less than B by the same argument, since reducing the outside set only increases the positive excess at n. Hence $u-1\ge Rg$ as claimed.

Run `python3 -IBS attain.py` for [exact controls](attain.py). For $m+n\le24$, $1\le\ell\le m+2$ and all $1\le d<N$, the replay checks the state counts and all six constructions across the three regimes. It verifies 20,087 devices realizing 16,791 equalities, including settings where several constructions work. It also checks the two examples above and the one-deficit exceptions. Necessity is the argument above.
