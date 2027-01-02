# The two-state comparison at every deterministic complexity

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · the two-state case.** An observer requests one bit per use of a classical device. From its current state the device draws the next bit and its next state jointly, using the same rule on every use. Let $P_d(w)$ be the largest probability of a specified binary word w with d states, optimizing the rule and initial distribution. Let $D(w)$ be the least number of states for probability one.

**Theorem.** For every nonempty binary word w, writing $D=D(w)$,

$$
P_2(w)\le P_2(0^{D-1}1)=
\begin{cases}
1 & D\le2,\\
8/27 & D=3,\\
g_{\lfloor(D-1)/2\rfloor}& D\ge4,
\end{cases}
\qquad
g_x=\frac{x^x}{(x+1)^{x+1}}\quad (x>0).
$$

Thus the conjectured comparison holds for two states without a length restriction. At every odd $D=2h+1\ge5$ a different record $(01)^h00$ also attains the bound. The last two zeros are unique as a pair, so its complexity is $2h+1$. Alternate states, emitting 0 on odd uses and choosing 1 with probability $h/(h+1)$ on even uses. This gives $g_h$.

[All equality cases from complexity five](EQUALITY.md) · [The next gap at observer 19](CLOCK.md)

We use the [two-state tick calculation and complexity-five bound](../complexity_five/TWO.md) and [Zhang and Cui's comparison through complexity four](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178). The reduction separates the first failed deterministic prediction from its continuation. If that failure is late, the same two transition rows must account both for a long regular prefix and for what the observer sees after the failure. Seven small records are checked by [integer counting](check.py).

## The first failed prediction

Call the displayed piecewise function $F(D)$. In particular F is nonincreasing. The value $g_x$ is the maximum of $u^x(1-u)$ over $0\le u\le1$. For $x\ge1$,

$$
\frac1{3(x+1)}< g_x\le\frac1{2(x+1)}
$$

by $2\le(1+1/x)^x<e<3$. For the theorem it is enough to prove the upper bound $F(D)$, since the single tick attains at least this much. In the third case the alternating states can emit 0 for sure on uses of parity opposite to D, attempting a tick with probability $1/(h+1)$ on the other uses, for $h=\lfloor(D-1)/2\rfloor$.

Recall that D is the first positive index j whose suffix occurs in the word with its last bit omitted, using zero-based indices and allowing the empty suffix. A generator attaining certainty can fix a positive initial choice and one positive transition per state. Its first state repetition produces such a suffix. Conversely the earlier occurrence gives a deterministic loop. In particular a word of complexity D contains a factor of each smaller positive complexity r. Delete initial bits until reaching r, since each deletion can lower complexity by at most one. We also have $D(uv)\le |u|+D(v)$ for nonempty v. The probability of a word is bounded by the product of the separate optima for any disjoint ordered factors, by conditioning successively on the starting state at each factor.

Induct on D, starting with the cited results through five. Every even $D\ge6$ follows from the preceding odd complexity because $F(D-1)=F(D)$. Fix odd $D\ge7$. Let t be the length of the first prefix of complexity greater than two. Apart from interchanging bits there are just two forms.

* **A constant run** ends in $0^m1$ with $m\ge2$, optionally preceded by a single 1. Here $t=m+1$ or $m+2$.
* **An alternating run** ends in $(01)^m00$ with $m\ge1$, optionally preceded by a single 1. Here $t=2m+2$ or $2m+3$.

Indeed the first two bits are either equal, forcing a continuing constant, or different, allowing a continuing alternation or a constant from the second bit onwards. A prefix of length three with three equal bits is still possible, as is either continuation after two different bits.

The prefix costs at most $F(\max(3,t-1))$. For a constant run use the tick of length $m+1<D$ whenever this bound is needed in induction. For an alternating run use the bound $g_m$ proved below. If $t\le D-3$, put $r=D-t\ge3$. The remainder has complexity at least r and contains a factor of complexity r. Thus induction finishes the case by

$$
F(\max(3,t-1))F(r)\le F(t+r).
$$

Indeed the left side is at most $1/((t-1)r)$, the right side greater than $2/[3(t+r+2)]$. These suffice for $t\ge7$ or $r\ge15$. The [checker](check.py) verifies the other pairs $3\le t\le6$, $3\le r\le14$ directly.

From now on $D\le t+2$. The prefix contains a factor of complexity three, so if the remaining word has complexity at least three we can always use the two factors of complexity three at $D=7$, since $(8/27)^2<g_3$.

## Alternating runs

Use the largest probabilities $p=P(01)$ and $q=P(10)$ over the two possible starts of the **fixed** device. Write $a\ge b$ for its one-use probabilities of 0. If $p>1/4$ then the maximum occurs at the first state, as the second gives at most $b(1-b)$. The probabilities of 00 from the two states are therefore at most $a-p$ and b, both at most $1-p$ since $p\le1-b$. Similarly $P(11)\le1-q$ when $q>1/4$.

The isolated factor $(01)^m00$ costs at most $g_m$. If $p>1/4$ use $p^m(1-p)$, otherwise use $4^{-m}\le g_m$ by testing $u=1/2$ in the definition of $g_m$.

Write Y for the remaining word after this prefix, and suppose $m\ge2$. The target is at least $g_{m+1}$ for $t=2m+2$ and $g_{m+2}$ for $t=2m+3$. If $p\le1/4$ or $q\le1/4$, use $4^{-m}$ since the prefix also contains $(10)^m$. This suffices because

$$
4^{-m}\le g_{m/2}^2\le\frac1{(m+2)^2}\le g_{m+2}.
$$

The first inequality tests $u=1/2$ in $g_{m/2}$, and the last uses $(m+2)^2\ge3(m+3)$.

Now $p,q>1/4$.

* If Y contains 00, use $p^m(1-p)^2\le g_{m/2}^2$.
* If Y contains 11, take $j=m-1$ for the shorter prefix and $j=m$ for the longer. Before the first 00 there are both m disjoint copies of 01 and, as an alternative, j disjoint copies of 10. Take the geometric mean of the two bounds, giving
  $$
  p^{m/2}(1-p)q^{j/2}(1-q)\le g_{m/2}g_{j/2}.
  $$
  For $j=m$ the estimate above suffices. For $j=m-1$ and $m\ge3$ use $1/[(m+2)(m+1)]\le g_{m+1}$. For $m=2$ use $g_1g_{1/2}<g_3$.
* Otherwise Y alternates. Two copies of 01 in Y give $p^{m+2}(1-p)$. One copy gives $p^{m+1}(1-p)$ and $|Y|\le4$. The suffix obtained by dropping the first bit of Y already occurs in the initial alternation, hence $D\le t+1$ and $g_{m+1}$ suffices. With no copy, Y is empty, 0, 1 or 10. The suffix $0Y$ then occurs earlier, including an overlapping occurrence for 00, so $D\le t-1$ and $g_m$ suffices.

The possibility $m=1$ requires $D=7$, $t=5$ and is treated at the end.

## A tick and another 1

Here is the estimate for the other kind of failure. Whenever the record contains $0^m1$ with $m\ge3$ and also **another 1** anywhere outside that factor,

$$
P_2(w)\le g_{m-1}. \tag{1}
$$

Put $N=m+1$ and $n=N-2=m-1$. Write $Q=T_0$ for the matrix of probabilities of a 0 jointly with the next state. Work with strictly positive transition rules, then pass to the boundary by continuity. Let $\lambda>\mu$ be the eigenvalues of Q, with $|\mu|<\lambda<1$. Let u be the largest probability of a 1 over the two starts. An upper bound for the whole event is u times the largest probability of the isolated tick at N.

Recall the [two-state recurrence](../complexity_five/TWO.md#the-single-tick-at-every-length). For a fixed starting state, let $s_j$ be the probability of j zeros, so $s_0=1$ and $s_{j+2}=(\lambda+\mu)s_{j+1}-\lambda\mu s_j$. At fixed eigenvalues the tick probability $s_{N-1}-s_N$ is affine in $s_1$. The upper endpoint $s_1=1$ gives

$$
L_N=(1-\lambda)(1-\mu)\sum_{j=0}^{N-2}\lambda^{N-2-j}\mu^j.
$$

**Nonnegative second eigenvalue.** Both diagonal entries are at least $\mu$, giving $s_1\ge\mu$ and $u\le1-\mu$. The lower endpoint $s_1=\mu$ gives $\mu^{N-1}(1-\mu)\le g_n$ even before multiplication by u. For the upper endpoint put $z=\mu/\lambda$. Then

$$
u L_N\le(1-\lambda)(1-z\lambda)^2\lambda^n S(z),
\qquad S(z)=\sum_{j=0}^{n} z^j.
$$

This expression on the unit square has maximum $g_n$ at $z=0$. Indeed the edges $\lambda=0,1$ give zero. At $z=1$ its maximum over $\lambda$ occurs at $\lambda=n/(n+3)$, where its logarithmic derivative in z is $n/2-2n/3<0$. Decreasing z improves it. At an interior maximum, set $b=zS'(z)/S(z)$. The two derivative equations imply

$$
b=\frac{2z\lambda}{1-z\lambda},\qquad
n-b=\frac{\lambda}{1-\lambda},
\qquad
b=(n-b)\big(2z-(1-z)b\big).
$$

Since $(1-z)b=z-(n+1)z^{n+1}/S(z)<z$, this requires $b>(n-b)z$. But

$$
nzS(z)-(1+z)zS'(z)
=z\sum_{j=0}^{n-1}(n-1-2j)z^j\ge0
$$

by pairing terms from opposite ends. This gives the reverse inequality.

**Negative second eigenvalue.** Put $\mu=-r\lambda$, $0<r<1$. The condition $s_2\le s_1$ gives

$$
s_1\ge c=\frac{r\lambda^2}{1-\lambda+r\lambda},\qquad
u\le1-c=\frac{(1-\lambda)(1+r\lambda)}{1-\lambda+r\lambda}.
$$

At $s_1=c$ we have $s_2=c$, so the tick probability is $c L_{N-1}$. Since $c\le\lambda^2$ and the alternating sum in $L_j$ is at most $\lambda^{j-2}$, both endpoints after multiplying by u are bounded by

$$
(1-\lambda)^2\lambda^n\frac{(1+r\lambda)^2}{1-\lambda+r\lambda}.
$$

The quotient is convex in r, being $x+2\lambda+\lambda^2/x$ for $x=1-\lambda+r\lambda$. Its endpoints give the bounds $(1-\lambda)\lambda^n$ and $(1-\lambda^2)^2\lambda^n$. The latter is at most $g_{n/4}^2\le g_n$ for $n\ge2$. There is equality in this last comparison at $n=2$, and the log ratio has derivative $\log((n+1)/\sqrt{n(n+4)})<0$. This proves (1).

## Constant runs

Return to the prefix terminating in $0^m1$ with $D\le t+2\le m+4$. If there is any additional 1, (1) suffices whenever $m\ge4$ because $D\le2m$. If $m<4$, only $D=7,t=5,m=3$ remains.

With no other 1 the word is $0^m1 0^\ell$. Its complexity is $m+1$ when $\ell\le m$ and $m+2$ otherwise, by the suffix criterion. In the first case the one-tick formula applies directly. To see the comparison of its two terms explicitly, put

$$
A_N=\frac{4(N-1)}{N^2}\left(\frac{N-2}{N}\right)^{N-2}.
$$

For real $N>2$ it decreases since the log derivative is $1/(N-1)+\log(1-2/N)<0$. For $q\ge4$, $A_{2q}\le g_q$. This holds at four, and the log derivative of $A_{2q}/g_q$ is

$$
\frac2{2q-1}+\log(1+1/q)+2\log(1-1/q)
\le\frac2{2q-1}-\frac1q-\frac1{q^2}\le0 .
$$

Consequently $A_N\le g_{\lfloor(N-1)/2\rfloor}$ for $N\ge8$ and direct substitution covers $4\le N\le7$.

If $\ell>m$, write $N=m+1=2q$, so $D=2q+1$. For $q\ge4$ and $\mu\ge0$, the [tick proof](../complexity_five/TWO.md#the-single-tick-at-every-length) bounds the two endpoints by $A_N$ and $g_{N-1}$. Both suffice. For $\mu<0$ both endpoints are at most $\lambda^{N-2}(1-\lambda^2)$ by the alternating sums above. In addition at least N zeros must now follow. The probability of N zeros from either state is at most $\lambda^{N-1}$. Indeed the recurrence gives

$$
s_N=\lambda^{N-1}\frac{s_1(1-(-r)^N)+r\lambda(1-(-r)^{N-1})}{1+r},
$$

whose fraction is at most one by replacing $s_1$ and $\lambda$ by one. The product is at most $\lambda^{2N-3}(1-\lambda^2)\le g_q$ since $2N-3\ge2q$. This leaves only $q=3$, giving the prefix 000001000000 at complexity seven.

## Seven small records

At length five the first failure 00001 also occurs. A complexity-seven continuation then needs another 1 by the single-1 suffix calculation, so (1) already covers it. At $D=7$ the outstanding possibilities are the last prefix above and, up to complement, the two length-five prefixes 01011 and 01110. For the latter two, a remaining word of complexity three or more was already covered by the disjoint-factor bound. Its complexity must therefore be exactly two. Such a word starts with different bits and then continues alternating or stays constant from its second bit. If the alternation extends backwards over the last bit of the prefix, six states suffice. This leaves three possible continuations per prefix. The first prefix reaching complexity seven on each is listed below, as verified by the [checker](check.py).

| Prefix | Upper bound |
|---|---:|
| 000001000000 | $1/11$ |
| 010110111 | $35/792$ |
| 01011100 | $49/2640$ |
| 01011101010 | $1/11$ |
| 0111001111 | $1/12$ |
| 01110100 | $49/2640$ |
| 011100101 | $521/35640$ |

Each bound is strictly below $g_3=27/256$. Use [the two-list count](../complexity_five/TWO.md#counting-lists-for-the-two-states) with twelve independent draws for each state, each draw specifying the emitted bit and the next state. Conditional on the counts of the four types, each list is uniformly ordered and the lists remain independent. There are $\binom{15}{3}=455$ possible count vectors per list.

Fix the initial state to be 0 by relabelling. For every path of destinations the bits specify ordered prefixes of the two lists. Suppose these prefixes use counts u and v. Given total counts a and b there are $C(a-u)C(b-v)$ completions, where $C(x)=(\sum_i x_i)!/\prod_i x_i!$ and C is zero on negative counts. Distinct paths are disjoint because a pair of lists specifies its path. Sum the completions over paths and divide by $C(a)C(b)$. The table gives the largest such fraction over count pairs. This proves the bounds for every transition rule, completing induction.

Run `python3 -IBS check.py`. In addition to the table it checks the finite inequalities, the exceptional continuations and the second equality construction. The control for each prefix of length L sums the counts over all pairs of lists, recovering $4^{24}/2^L$ successes under uniform draws.
