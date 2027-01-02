# Four runs with one missing state

**PC-005056.** This completes the [four-run comparison](FOUR.md) for $g=1$. Use its notation. We must prove $P_d(w)\le c=c_d$ for

$$
 w=0^m1^n0^\ell1^s,\qquad s>n,\qquad d=m+n+\ell.
$$

The case $s\le n$ reduces to three runs there. For $d\le4$ use [the comparison through complexity five](../../complexity_five/README.md). Hence $d\ge5$ and $c>1/3$.

## Paying for a later exit

Suppose a target exit time is strictly above the number k of states on an ordered path of last departures. Give reward 1 for an exact exit, $\lambda$ for any later exit, zero for an earlier one, with $0\le\lambda\le1$. Conditional on this path, the expected reward Q satisfies

$$
 (1-\lambda) Q\le c_{k+1}.
$$

Use the [fixed jump list](../README.md#a-conditional-single-tick-bound) with the productive-state convention of [the first-stop proof](CUTS.md#conditioning-on-the-first-stop). Write $a=1-\lambda$. A list missing the target gives $aQ\le a(1-a)\le1/4$. A hit requiring at least two jumps has conditional probability at most $\delta_{k+1}$ from the [shared-switch estimates](../SWITCH.md#at-the-shared-output). Thus

$$
 aQ\le a-(1-\delta_{k+1})a^2\le\frac1{4(1-\delta_{k+1})}\le c_{k+1}
$$

by [the scalar table](../SWITCH.md#two-scalar-checks).

For a hit on jump one, with count parameter u, count zero misses early, count one hits, and higher counts miss late. The expectation is
$$
 Q=\lambda+(1-u)^k(ak u-\lambda).
$$
Put $b=k+1$. The derivative in u is $k(1-u)^{k-1}(1-ab u)$. If $ab\le1$, the supremum gives $aQ\le1/4$. Otherwise maximizing at $u=1/(ab)$ gives
$$
 aQ\le a-a^2+a^2(1-1/(ab))^b\le c_k .
$$
For the last inequality the middle expression is nondecreasing up to $a=1$. With $x=1/a$, its derivative in a multiplied by x is
$$
 x-2+(2+(b-2)x/b)(1-x/b)^{b-1}.
$$
A quick check uses the arithmetic-geometric mean. This expression vanishes at zero and its derivative in x is $1-(1+(b-2)x/b)(1-x/b)^{b-2}\ge0$ for $0\le x<b$, since the $b-1$ factors in the product have mean one. Alternatively it is nonnegative directly if $x\ge2$. For the remaining $0\le x<2$ the ratio of the last product to $2-x$ starts at one and has nonnegative logarithmic derivative, with numerator $(b-1)(b-2)x^2$ over $(b-x)(2b+(b-2)x)(2-x)$. This proves the estimate. Average over the lists and the simplex mixture.

## Which owners must be distinct?

Recall $C_j=0^j1^s$, $B_j=1^j C_\ell$, $A_j=0^j B_n$, and write

$$
 B=M(B_n),\quad H=M(B_{n-1}),\quad h=M(C_\ell),\quad L=M(C_{\ell-1}),\quad t=M(C_0).
$$

Assume $M(A_m)>c$. Then $c<B\le H\le h\le L\le t$.

* If $H\ge1-c$, select owners of $B_1,\ldots,B_{n-1}$ and $C_0,\ldots,C_\ell$. These $n+\ell$ states are distinct since all their values exceed half. At each, every $A_j$ including $A_0$ costs at most c by incompatibility. The first-stop argument for $A_m$ has m states outside and needs the first 1 at $m+1$. Thus even a tick before entrance costs at most $c_m\le c$, impossible.
* If $L\le1/2$, select the $m+n$ owners of $A_1,\ldots,A_m$ and $B_1,\ldots,B_n$ as in [the four-run proof](FOUR.md). The prefixes ending at the first zero of the third run have probability above $c/L>2/3$ there. They are pairwise incompatible and incompatible with all $C_i$. Start instead at an owner of $C_\ell$. Entrance costs less than $1/3$, while the required first 1 at $\ell+1$ with $\ell$ outside states costs at most $c_\ell\le c$. This contradicts $h>c$.

It remains to treat $H<1-c$ and $L>1/2$. Select owners of $A_j$ for $1\le j\le m$ and of $C_i$ for $0\le i<\ell$. At each selected $A_j$ owner x we have

$$
 P_x(0^j1)>c/H>1/2,\qquad P_x(0)>c/B .
$$

The first inequality uses $c>1/3$. Hence the m states are distinct. The $\ell$ selected $C_i$ owners are distinct too. At any such owner of value $v\ge L$, $0^j1^n0$ conflicts with the selected suffix. Thus $A_j$ costs at most $L(1-v)\le1/4$. This proves disjointness, leaving n outside states.

## A common bound for two continuations

We will show that at every selected $A_j$ owner, $C_i$ costs strictly less than h for $0\le i\le\ell$. For $i\ne j$, conflict with $0^j1$ gives a bound below $1-c/H\le1-c/h<h$. For the matching index j, put

$$
 \lambda=\begin{cases}
 h & L\le1-h,\\
 1-c/h & L>1-h,
 \end{cases}
 \qquad D=c+\lambda h .
$$

In both cases $0<\lambda\le h$, $h(1-\lambda)\le c$ and $D\ge h$. We claim that from **every** starting state y,

$$
 P_y(B_n)+\lambda P_y(C_0)\le D. \tag{1}
$$

This suffices. Require j zeros at an $A_j$ owner x and then apply (1). The resulting score $P_x(A_j)+\lambda P_x(C_j)$ is at most D. The first term exceeds c, so $P_x(C_j)<h$.

For (1), stop at the first 0 or on entering the selected $m+\ell$ states by ones. The first term needs the first zero at $n+1$ and then $C_{\ell-1}$. The second needs more than n ones. A path never stopping earns only $\lambda$.

**A zero before entrance.** The positive excess over any skeleton with at most n states permits the later-exit estimate. For $L>1-h$, use rewards 1 at $n+1$ and $\lambda$ later. The bound is $c_{n+1}/(1-\lambda)\le h=D$. For $L\le1-h$, instead use L at $n+1$ and h later. The peak estimate gives
$$
 h+(L-h)c_n\le h+(1-2h)c\le c+h^2=D
$$
since $h\ge c>1/3$.

**Entrance.** After more than n ones the score is at most $\lambda$. Otherwise let b be the number of ones still needed before the prescribed zero, $0\le b\le n$. The two remaining events are $1^b C_\ell$ and $1^{b+s-n}$. They are incompatible since $s>n$.

* At the $C_0$ owner let $u=P_x(1^b0)\le1-t$. The score is at most
  $Lu+\lambda(1-u)\le\lambda+(L-\lambda)(1-L)\le(1+\lambda)^2/4\le D$.
  For $\lambda=h$ the last step uses $(1+2h-3h^2)/4\le1/3$. For $\lambda=1-c/h$ it uses $2h(1-\sqrt h)\le8/27<c$.
* At a selected $C_i$ owner with $i>0$ and $b>0$, put $a=P_x(1^b)\le1-L$. The first event has probability at most $ah$, and both need those b ones. The score is at most $a(h+\lambda(1-h))\le h$.
* At the same owner with $b=0$, both events conflict with $C_i$. Their probabilities sum to at most $1-L$. If $L>1-h$ this suffices. Otherwise $\lambda=h$ and the first probability is at most h. Hence the score is at most $h+h(1-L-h)\le c+h^2$, since $h(3/2-2h)\le9/32<c$.
* At an $A_j$ owner with $b>0$ both events need 1, giving less than $1-c/B<h$. With $b=0$ and $j\ne\ell$ both events conflict with $0^j1$, giving less than $1-c/H<h$.

**A possible return to the same state.** The only outstanding entrance is at exactly n ones into the selected $A_\ell$ owner z, possible only for $\ell\le m$. Its score is
$$
 S=f+\lambda P_z(1^{s-n})\le f+\lambda(1-w),
 \qquad f=P_z(C_\ell),\quad w=P_z(0^\ell).
$$
Every start in (1) is now bounded by $\max(D,S)$ after averaging. If $S>D$, start at z, require $\ell$ zeros and then score (1) using this upper bound S. It gives
$$
 c<P_z(A_\ell)\le wS-\lambda f
 \le (w-\lambda) f+\lambda w(1-w).
$$
If $w\le\lambda$ the last side is at most $1/4$. Otherwise replace f by h. The resulting expression increases up to $w=1$, since its derivative is $h+\lambda-2\lambda w\ge0$. Its maximum $h(1-\lambda)$ is at most c. This contradiction proves (1) and hence the exclusion at all selected $A_j$ owners.

## The final stop

For $L\le1-h$ add owners of $B_1,\ldots,B_n$ to the m earlier $A_j$ owners. They have $P_x(1^j0)>c/L>1/2$ because $L\le1-h<1-c$. Thus these n are distinct and separate from the m earlier owners. Also $P_x(1)>c/h$ since $C_\ell$ follows $1^j$. At these states every positive-index $C_i$ costs less than $1-c/h<h$. For index zero we need a further comparison.

Apply (1) with $B_j$ instead of $B_n$ and the same $\lambda=h$, D. To prove this version for $1\le j<n$, stop also at the owners of $B_k$ for $j<k\le n$. They are distinct from the previous stopping set. Indeed their $1^k0$ prefixes having probability over half exclude both the early owners and all selected $C_i$ owners. There are j states outside. A first zero before entrance now needs time $j+1$, so the same bound works. At each original entrance, the remaining comparison is $1^b C_\ell$ against $1^{b+s-j}$, $0\le b\le j$. The latter event is contained in the one previously bounded for b, including at the exceptional state z.

At each additional entrance the required $1^b0$ conflicts with $1^k$, of probability above $c/h$. The score is at most

$$
 h+(L-h)(1-c/h)\le h+(1-2h)(1-c/h)
 \le h+(1-\sqrt{2c})^2<c+h^2.
$$

The penultimate step uses the arithmetic-geometric mean inequality. The last uses $1/3<c<h\le1/2$ and $(1-\sqrt{2/3})^2<1/12\le c-h(1-h)$. Thus $P_x(B_j)+hP_x(C_0)\le c+h^2$ at every start. At the owner of $B_j$ this gives $P_x(C_0)<h$ as required, also true for $j=n$ by (1).

In the trial for h stop on entering the m early owners or the n owners of the $B_j$, or on the first 1. All entrances cost strictly less than h, and the $\ell$ outside states must tick at $\ell+1$, giving at most $c_\ell\le c<h$. This is impossible.

For $L>1-h$, an owner of $C_\ell$ is distinct from all m selected $A_j$ owners by (1) and its consequence, and from all $\ell$ selected $C_i$ owners by incompatibility since $L+h>1$. Include it in the stop for a trial attaining B. The remaining $n-1$ states need the first zero at $n+1$, which costs at most c conditionally. For an entrance at one of the original $m+\ell$ states, use the bounds in [the four-run proof](FOUR.md) for the trial for B. They require only $q>c/B$ at each $A_j$ owner, $L>1/2$ and entrance probability at n at most $1/e$ given the ordered path. These conditions hold since $n-1<n$. All these entrances cost strictly less than B.

At the additional state, entrance at exactly n earns h and earlier entrance earns at most $(1-h)h$, since a 1 is needed and then eventually $C_\ell$. The [entrance calculation at equality](SINGLE.md#the-entrance-calculation-at-equality), part 1 with target n, gives at most $c_n\le c<B$ for $n\ge2$. At $n=1$ entrance must be immediate and the bound is $1/4$. This last averaging contradiction proves the theorem.
