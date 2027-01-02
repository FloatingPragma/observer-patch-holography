# The single-tick comparison for all four-run words

**PC-005056.** Use the [same autonomous binary device](README.md). If a word w has four maximal constant runs, deterministic complexity N, and $g=N-d\ge1$, put $r=\max(1,\lfloor d/g\rfloor)$ and $c=c_r=(r/(r+1))^{r+1}$. Then

$$
 P_d(w)\le c.
$$

This is the [exact benchmark](README.md) at the same complexity for $d<N\le2d$. For $N>2d$ the bound of a quarter leaves the comparison open. The [three-run theorem](WAITS.md) covers any smaller number of runs.

Interchange the bits if necessary and write $w=0^m1^n0^\ell1^s$ with positive exponents. By the [suffix criterion](../../complexity_five/TWO.md#the-finite-list), for $s\le n$ the longest terminal substring with an earlier occurrence is $0^{\min(m,\ell)}1^s$. Thus the complexity is $n+\max(m,\ell)$ and either the first or last three runs already have that complexity. The three-run bound suffices, including for $g=1$ in this case.

Assume $s>n$. The longest repeated terminal substring is $1^{s-1}$, so $N=m+n+\ell+1$. For $g=1$ see [one missing state](FOUR_SINGLE.md). Hereafter assume $g\ge2$. We may take $d\ge4$, since for smaller d the [bounds through complexity five](../../complexity_five/README.md) and [two-state comparison](../../two_states/README.md) suffice. In particular $g=2$ implies $r\ge2$.

**Why the fourth run matters.** For $w=0^a1^a0^a1^{a+1}$ with $a\ge2$ the complexity is $3a+1$. At $2a+1\le d<3a+1$ every factor with at most three runs can be emitted with certainty. The whole word is bounded by the benchmark, including $8/27$ at $d=2a+1$ for $a\ge2$.

## Three groups of suffixes

Fix one device and write $M(W)=\max_x P_x(W)$ for its best probability of a word W over starting states. Call a maximizing state an owner. Dropping initial bits can only increase M. Use

$$
 C_j=0^j1^s,\qquad B_j=1^j C_\ell,\qquad A_j=0^j B_n,
$$

including $C_0=1^s$, $B_0=C_\ell$, $A_0=B_n$. Suppose $M(A_m)>c$. Write

$$
 B=M(B_n),\quad H=M(B_{n-1}),\quad h=M(C_\ell),\quad L=M(C_{\ell-1}),\quad t=M(C_0).
$$

Then $c<B\le H\le h\le L\le t$. Suffixes from the first N offsets are pairwise incompatible. Two incompatible events each costing more than half at their owners require distinct owners.

We use the [first-stop argument](CUTS.md#conditioning-on-the-first-stop). In a trial starting at a maximizing state, stop at the first opposite bit or at first entrance into specified states by constant-bit moves, allowing immediate entrance. With k states outside and a target on use $k+g$, a path stopping by the opposite bit has conditional probability at most c of meeting the target, since $k\le d$. Multiply by the maximum reward after that bit. The same argument applies to entrance on a positive number of moves. For an entrance target strictly above k we will also use the simple conditional bound $1/e$. Immediate entrance has zero probability of any positive target. These are bounds conditional on each ordered path of last departures, including the final edge, with nonstopping paths contributing zero.

## If $L\le1/2$

Select owners of $A_1,\ldots,A_m$ and $B_1,\ldots,B_n$. At each, the prefix ending at the first zero of the third run, respectively $0^j1^n0$ and $1^j0$, has probability above $c/L\ge1/2$ since the rest costs at most L. These prefixes are pairwise incompatible. All are also incompatible with every $C_i$, since $s>n$. Thus the $m+n$ owners are distinct and every $C_i$ costs strictly less than $1-c/L\le L$ there.

There are $k=\ell+1-g$ states outside. If $k\le0$ this already contradicts the existence of an owner of $C_{\ell-1}$. In the trial for L the required first 1 is at use $\ell=k+g-1>k$, while every entrance costs less than L. The first-stop argument gives

$$
 L\le c_{\max(1,\lfloor k/(g-1)\rfloor)}<1/e.
$$

For $r=1$ we have $N<3g$ and $k=N-m-n-g<2(g-1)$, giving $L\le1/4$, impossible. For $r\ge2$ we have $1-c/L<1-ec<c$ since $c\ge8/27$. Now every entrance costs less than h as well. Start instead at an owner of $C_\ell$. Its tick is due at $k+g$, giving $h\le c$, again impossible.

## If $H\le1/2<L$

Select the m owners of $A_j$ for $1\le j\le m$. Each satisfies

$$
 q=P_x(0)>c/B,\qquad P_x(0^j1)>c/H\ge1/2,
$$

by bounding what comes after the first zero and after the first 1 respectively. They are distinct. Also select the $\ell$ owners of $C_i$ for $0\le i<\ell$, all with probability at least L. At each such owner with value $a=M(C_i)$, every $A_j$ for $j\ge1$ costs at most $a(1-a)$. Indeed $0^j1^n0$ conflicts with $C_i$, and $C_{\ell-1}$ after it costs at most $L\le a$. Thus these are $m+\ell$ distinct states.

Start a trial for B. The outside has $k=n+1-g<n$ states, so the first zero at use $n+1=k+g$ costs at most $c<B$ conditionally. At entrance let v be the conditional probability of entering at n ones, so $v\le1/e$. A later entrance always fails.

* At an owner of $C_0$ the remaining $1^b0$ for $0\le b\le n$ conflicts with $C_0$ and is followed by $C_{\ell-1}$. The cost is at most $t(1-t)\le1/4$.
* At an owner of $C_i$ with $1\le i<\ell$, write $a=M(C_i)$ and $q=P_x(0)\ge a$. At exactly n the required $C_\ell$ is incompatible with $C_i$ and both begin with zero. Earlier we need a 1 followed eventually by $C_\ell$, whose maximum is at most a. The conditional bound is
  $v(q-a)+(1-v)(1-q)a\le\max((1-a)/e,(1-a)a)\le1/4$
  by maximizing the affine function on $a\le q\le1$.
* At an owner of $A_j$, the exact reward $P_x(C_\ell)$ is at most $q-c$: the event $A_j$ is incompatible with $C_\ell$, has probability above c and also begins with zero. Earlier we need a 1. Hence the conditional cost is at most
  $$
  v(q-c)+(1-v)(1-q)\le v(c/B-c)+(1-v)(1-c/B)
  $$
  because $v<1/2$. We show the bound is at most B, with strict inequality in the conditional cost since $q>c/B$.

At $v=0$ use $B(1-B)\le c$. For $r=1$, $k=n+1-g=N-m-\ell-g<2(g-1)$, so entrance at n has excess at least $g-1$ and $v\le1/4$. At $v=1/4$, $c=1/4$, the bound is $11/16-1/(8B)<B$ by $B+1/(8B)\ge1/\sqrt2$. For $r\ge2$ use $v\le3/8$ and $c\ge8/27$. At $v=3/8$ the bound is $5/8-3c/8-c/(4B)$. Its difference from B is largest at $B=c$, since $B\ge c>1/4$. There the bound equals $3(1-c)/8<c$. Interpolation covers all v.

Averaging gives a strict contradiction to the definition of B.

## If $H>1/2$

Select owners of $B_j$ for $1\le j<n$ and of $C_i$ for $0\le i\le\ell$. All $n+\ell$ states are distinct. Start a trial for $A_m$. There are $k=m+1-g<m$ states outside. The first 1 at $m+1$ costs at most c. On entrance by zeros the remainder is $A_b$ for $0\le b\le m$, or the target has passed.

* At each $C_i$ owner with $i<\ell$, use incompatibility of $0^b1^n0$ with $C_i$ and the bound L on the remainder to get at most $1/4$.
* At a $B_j$ owner put $a=M(B_j)$ and $P=P_x(B_n)\le1-a$. At exactly m zeros the reward is P. Earlier we need a zero of probability at most $1-a-P$, then eventually $B_n$ of maximum $B\le a$. With $v\le1/e$ the conditional chance of entering at m, the bound is
  $vP+(1-v)(1-a-P)a\le\max((1-a)/e,a(1-a))\le1/4$.
* At the selected $C_\ell$ owner z every $A_b$ with $b\ne\ell$ costs at most $h(1-h)$ by conflict at $0^b1$ and the bound $H\le h$ on the remainder. Thus we must have $\ell\le m$ and $P_z(A_\ell)>c$, forcing $h<1-c$.

If $g\ge\ell+2$, entrance exactly at $m-\ell$ zeros also has positive excess over k. Use the same affine estimate as for a $B_j$ owner with $P=P_z(A_\ell)$ and $a=h$. For other times the required first-1 use differs from that for both $A_\ell$ and $C_\ell$, giving the early or late bound $(1-h-P)H$. This again costs at most $1/4$.

### Leave z available

Repeat the stop without z. The outside now has $m+2-g$ states. A first 1 before entrance costs at most $H/e$ since $m+1$ still has positive excess and the continuation costs at most H. For $r\ge2$ this is strictly below c by $H\le h<1-c$ and $c\ge8/27$. For $r=1$ we have $g\ge3$ as $d\ge4$. The case still at issue has $\ell\ge g-1$, so $n+\ell\ge3$ and $m+1=N-n-\ell<3(g-1)$. The outside count is therefore below $2(g-1)$ and the tick alone costs at most $1/4$.

If $g\ge3$, entrance at m still has positive excess, so the same entrance bounds finish. For $g=2$, only entrance to a $B_j$ owner at m can cost more than c. Consequently at one of them $P_x(B_n)>c$. Its prescribed $1^j0$ probability is at least $H$, and this conflicts with $1^n$. Since $C_\ell$ follows $1^n$,

$$
 c<h(1-H),\qquad h>2c,\qquad
 H<\frac{1-2c}{1-c}<2c .
$$

The final inequality uses $c\ge8/27$. Now for each $1\le j\le m$ an owner of $A_j$ has $P_x(0^j1)>c/H>1/2$. These m distinct states are disjoint from all selected $B_j$ and $C_i$ owners with $i<\ell$, by the entrance bounds there for $b>0$. They exhaust the outside.

Every state except the selected $C_0$ owner therefore satisfies $P_x(B_n)+P_x(C_0)\le1/2$. Indeed the m outside states and the selected positive-index $C_i$ owners have $P_x(0)>1/2$, while each selected $B_j$ owner spends over half on a third incompatible event. At the selected $C_0$ owner,

$$
 P_x(B_n)+\tfrac12 P_x(C_0)\le t(1-t)+t/2\le 9/16.
$$

This last upper bound thus holds everywhere. From z, require $\ell$ zeros and then score these two events with the same weights. The expectation is $P_z(A_\ell)+h/2>2c\ge16/27>9/16$, impossible. This proves the bound.

## Attaining clocks and checks

For $s>n$ let
$$
 k_A=m+1-g,\qquad k_B=n+1-g,\qquad k_C=\ell-g .
$$
If any of these numbers k satisfies $k\ge rg$, equality holds. Use the [clock with blocks of g states](README.md#attaining-the-value) on k states. There are exactly r blocks since $k\le d$. The target exit at use $k+g$ of this clock costs $c_r$. Emit all other finite pieces deterministically with one state per bit and use a final state emitting permanent 1.

| Choice | Before clock | Clock emission through target | After clock before permanent 1 |
|---|---|---|---|
| A | empty | $0^m1$ | $1^{n-1}0^\ell$ |
| B | $0^m$ | $1^n0$ | $0^{\ell-1}$ |
| C | $0^m1^n$ | $0^\ell$ including 0 on exit | empty |

Each construction uses d states. Hitting the target suffices. These are sufficient conditions only.

Run `python3 -IBS four.py` for [finite controls](four.py). These check prefix incompatibilities, the suffix test on 24,192 words, the integer cutoffs, the derivative identity at rational arguments and 86 attaining clocks with two final-run lengths each. The arguments at arbitrary sizes use no enumeration.
