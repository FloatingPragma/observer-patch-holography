# Equality with one missing state

The [same six tests](ATTAIN.md) also hold for $g=1$. In this case $k=m$, $u=n-1+e_0$ and $R=\max(k,u)$. Thus the answer is exactly $c_R$ except for two strictly smaller cases.

* $\ell=m$ and $m>n-1$.
* $\ell\ge m+2$ and $n>m$.

This concerns the sharper bound. Equality with the benchmark $c_d$ itself occurs **exactly when $n=1$ and $\ell<m$**, since otherwise $R<d$ or the first exception applies. The table's devices attain all the stated equalities. We prove the remaining upper bounds and strictness.

## The entrance calculation at equality

Use the [shared switch proof](../SWITCH.md) with the [productive-state restriction](ATTAIN.md#necessity) for kernels with zero entries. Here is what equality in its scalar bounds entails. Suppose the target entrance time is $j\ge2$, there are at most $j-1$ outside states and we bound the reward at exactly j by E, earlier by $qE$, later by zero. Write $p=1-q$.

On a last-departure path with l outside states, the [fixed jump list](../SWITCH.md#at-the-shared-output) gives the following bounds. A list missing the target costs at most $qE$. A hit on the first jump costs at most $E M_l(q)$. A hit on a later jump costs at most $E[q+\delta_j(1-q)]$ with $\delta_j$ as in that proof. An immediate entrance costs at most $qE$.

1. For $E=p$ all three bounds are at most $c_j$, and equality requires $l=j-1$ and $p=j/(j+1)$. Indeed the [scalar table](../SWITCH.md#two-scalar-checks) gives $1/[4(1-\delta_j)]<c_j$ in each row, and $qp\le1/4<c_j$. The remaining maximum is $p M_{j-1}(1-p)=p(1-p/j)^j$, unique at the stated p. A smaller l gives strict inequality there.
2. For $E=f_{n-1}(q)$ with $n\ge2$, the same proof gives $\max(c_j,c_{n-1})$. If $j>n-1$, equality requires $p>1/2$, hence $E=p$, and the conditions of part 1. Indeed for $q\ge1/2$ the endpoint bounds in the scalar proof are strict. At 1 the value is $c_{n-1}$. At $1/2$ the bounds are $1/(2\sqrt e)<c_j$ for $j\ge3$ or $9/32<c_2$ for $j=2$, and $(1+\delta_j)/4<c_j$.

These are conditional bounds. If their maximum is needed in an average over paths, some path with the required number of states must have positive probability.

## Sorting the two waits

First let $n\ge2$. If $\ell>m$ reserve a state z maximizing $h=P_z(0^\ell)$. Otherwise reserve no state. Among the remaining $m+n-1$ states sort the probabilities $a_s$ of a 1. Let p be the m-th smallest, $q=1-p$, and $B_0=f_{n-1}(q)$. Let B be the actual maximum from any state of the second wait $1^n0^\ell$.

**Second wait.** Stop upon the first 0 or entry by ones into the m lowest states of the list or z when reserved. There are $n-1$ states outside. A first 0 before entrance costs at most $c_{n-1}$. At an ordinary entrance the probability of 0 is at least q. The [entrance bound](WAITS.md#entrance-estimate) gives at most $B_0$, ignoring all but the first terminal zero. At z the exact and early rewards are at most $h,(1-h)h$. Part 1 above gives $c_n$. Thus $B\le B_0$ when $\ell\le m$, and $B\le\max(B_0,c_n)$ when $\ell>m$.

**First wait.** If $B\le B_0$, the whole word costs at most $\max(c_m,c_{n-1})$. For $m\ge2$ stop on the first 1 or entrance by zeros to the n highest states of the list or z when reserved. A first 1 before entrance costs at most $c_{m-1}$. At any ordinary entrance use part 2 at $j=m$, since $B_0,qB_0$ bound the exact and early rewards. At z the first 1 is needed within $m+1\le\ell$ uses, giving at most $h(1-h)$. For $m=1$ each ordinary start instead costs at most $qB_0\le c_{n-1}$ and the same z bound applies. If $B>B_0$ we necessarily reserved z and already have the bound $c_n$ on B. This proves the required upper bounds.

## When the final zeros prevent equality

**First exception, $n\ge2$.** Here $m>n-1$ and $\ell=m$. Equality at $c_m$ would require $B=B_0=p=m/(m+1)>1/2$. Indeed part 2 forces the stated p. A smaller actual B scales down both ordinary entrance rewards in the first wait. Moreover some first-wait entrance path must visit all $m-1$ outside states before entering the n highest states by zeros.

Now attain B in the second wait. A first 0 before ordinary entrance costs strictly less than p. At an entrance state with zero probability at least $1/2$ the bound is at most $1/2$. At any other entrance state, the reward at exactly n is at most $1/2$, and an earlier entrance still requires a 1 of probability at most p. Thus some earlier entrance must attain p, forcing certainty of the rest after that next 1. In particular some state y emits m zeros with certainty. It cannot lie among the n highest states, all of which can emit 1. It cannot be on the required first-wait entrance path either. From any of that path's $m-1$ states one can follow the remaining simple path by zeros and emit 1 by use m. This is a contradiction.

**Second exception, $n\ge2$.** Here $n>m$ and $\ell\ge m+2$. Equality at $c_n$ forces $B>B_0$ by the first-wait estimate, hence $B=c_n$. In the second wait every maximizing start must enter z by ones before a 0, since all other alternatives have strictly smaller bounds. Immediate entrance cannot suffice. Thus each such start emits 1 certainly. By part 1 some positive entrance path visits all $n-1$ outside states and $h=n/(n+1)$.

In fact $P_z(0)=h$. If it were larger, the reward on every earlier entrance to z would be at most $a_z h<(1-h)h$. Every positive path of last departures to z gives such an entrance with positive probability by taking no excursions. This strict loss would prevent equality. Consequently z can emit a 1 and, conditional on emitting 0, must give another $\ell-1$ zeros with certainty.

Since the full word attains B, the initial m zeros are certain and each reached start for the second wait attains B. On a positive such prefix the m states before those zeros have distinct certain first-one times from 2 to $m+1$. All emit 0 with certainty on their next use. They are disjoint from z and the $n-1$ states on the required entrance path to z, each of which can emit 1. This exhausts $d=m+n$ states. None can emit $\ell-1\ge m+1$ zeros with certainty, a contradiction.

## The one exceptional bit

For $n=1$ we have $R=m$. If $\ell>m$ the [long silence bound](../README.md#a-long-silence-after-the-tick) with $d=m+1$ gives $c_m$. If $\ell\le m$, the first tick at $d+1=m+1$ gives the same bound. Equality for $\ell=m$ would require a state guaranteeing m zeros after that tick. Such a state cannot have a positive path to a tick, since any such path can be shortened to at most m uses. Remove it from the first-tick calculation. For $m\ge2$ the reduced dimension gives a strictly smaller bound. At $m=1$ there would be no productive state at all.
