# The single-tick comparison for every word of up to three runs

**Physics Commons PC-005056.** A d-state autonomous device emits one bit on each use, with arbitrary joint probabilities for the bit and next state at each state. Write $P_d(w)$ for the best probability of the word w over all such devices and starting distributions. Put $c_r=(r/(r+1))^{r+1}$.

**Three runs.** For $m,n,\ell\ge1$, let $N=m+n$ if $\ell\le m$ and $N=m+n+1$ otherwise. If $d<N$, put $r=\max(1,\lfloor d/(N-d)\rfloor)$. Then

$$
 P_d(0^m1^n0^\ell)\le c_r.
$$

Indeed N is the [deterministic complexity](../../complexity_five/TWO.md#the-finite-list). For $\ell\le m$ the final $10^\ell$ occurs just once while $0^\ell$ occurs earlier. For $\ell>m$ the final $0^\ell$ occurs just once while $0^{\ell-1}$ occurs earlier within that run. Throughout $d<N\le2d$ the bound is exactly the [first-tick benchmark](README.md) at the same complexity. It is an upper bound on these words, with no claim that each attains it. Beyond $2d$ it gives $1/4$. Interchanging the bits preserves the result. A word with only two runs $0^m1^n$ has complexity $m+1$ and its first tick suffices. A constant word needs a single state.

**Sharper bound.** Let $g=N-d\ge1$ and $e_0=N-m-n$. In the displayed bound one can replace r by
$$
 R=\max\left(1,\left\lfloor\frac{\max(m+1-g,n+e_0-g)}{g}\right\rfloor\right).
$$
Both counts in the maximum are at most d. This can strictly improve the comparison. The [equality criterion](ATTAIN.md) decides exactly which words attain the stronger bound for every deficit. For $N>2d$ it proves strict inequality below one quarter for every three-run word. The single tick also falls below one quarter there, so this leaves their ordering open in general.

For example `000011110` has complexity eight. At four, five and six states this gives $1/4,1/4,81/256$ respectively at the benchmark. The sharper upper bound is $1/4$ in all three cases. The earlier [shared-switch theorem](../SWITCH.md) gives a dimension bound and covers the single missing state $d=N-1$ at the benchmark. We now obtain the sharper bound also with [one state missing](SINGLE.md).

**Disjoint waits.** More generally take any positive integer r. Suppose a word contains $0^m1$ and $1^n0$ on disjoint intervals in either order. If

$$
 m+n-\lfloor m/(r+2)\rfloor-\lfloor n/(r+2)\rfloor\ge d+1,
$$

then its probability is at most $c_r$. This statement also applies to words with many changes of bit. To compare with the peak at a given $d<N\le2d$, use $r=\lfloor d/(N-d)\rfloor$ for the complexity N of the whole word.

## Entrance estimate

Fix a device. As in the [first-tick proof](README.md) take positive transition probabilities and pass to a limit at the end. Let $a_s$ be the probability of emitting 1 at state s and order the states with $a_1\le\cdots\le a_d$. Define

$$
 X(m)=m-1-\lfloor m/(r+2)\rfloor,\qquad
 f_r(b)=\begin{cases}
 1-b&0\le b\le1/2,\\
 b M_r((1-b)/b)&1/2\le b\le1.
 \end{cases}
$$

The [weighted bound](WEIGHTED.md) uses $M_r(t)=((r+t)/(r+1))^{r+1}$. As in the [finite entrance estimate](../SHARP.md#short-then-long), $f_r$ decreases to $c_r$ and $b f_r(b)\le c_r$. Indeed on the upper half the logarithmic derivatives of $f_r(b)$ and $b f_r(b)$ with respect to $\log b$ are $j-(r+1)/(1+(r-1)b)$ for $j=1,2$ respectively. On the lower half use $b(1-b)\le1/4$.

Let $x=X(m)$. For any $0\le u\le\min(d,x)$,

$$
 u/(m-u)\le x/(m-x)< r+1,
$$

since $(r+2)(m-x)>m$. Designate u states as outside. Stop at the first 1 or on entering the other states by zero transitions. If the start lies inside, entrance occurs immediately. Otherwise condition on the last-departure path before this stop, including the exit edge. The non-exit matrix is the zero kernel on the u outside states. Each timing estimate below is conditional on this particular path. After the exit edge the continuation has the law from its destination, independently of the excursion counts. For an exit emitting 1, the conditional chance of timing it at $m+1$ is at most $c_r$ by the peak theorem. For entrance to a state s, let $p_j$ be the conditional probability of j zeros through entrance. The desired tick probability is

$$
 b p_m + \sum_{j<m}p_j P_s(0^{m-j}1),\qquad b=a_s.
$$

The events in the sum are disjoint and start with zero. Their probabilities from s sum to at most $1-b$. Choose the most likely earlier entrance time J. If $b\le1/2$, use $p_m+p_J\le1$ to bound the expression by $1-b$. Otherwise [the weighted bound](WEIGHTED.md) at target m gives $b p_m+(1-b)p_J\le f_r(b)$. The skeleton has at most u states, so the displayed inequality for u permits this r. Starting inside gives at most $1-b\le f_r(b)$ by $M_r(t)\ge t$. This also treats $u=0$ without conditioning.

If $x\ge d$ use all d states outside. Otherwise choose the first x states outside. Taking the maximum over starts gives

$$
 \max_s P_s(0^m1)\le
 \begin{cases} c_r&x\ge d,\\ f_r(a_{x+1})&x<d.\end{cases}
$$

## Disjoint intervals

Write $x=X(m)$ and $y=X(n)$, using the same function for both run lengths. If either reaches d the single factor suffices. Otherwise the hypothesis is $x+y\ge d-1$. The entrance estimate bounds the two waits by $f_r(a_{x+1})$ and $f_r(1-a_{d-y})$ upon interchanging the bits for the second. Since $d-y\le x+1$, their product is at most

$$
 f_r(p) f_r(1-p)= b f_r(b)\le c_r,\qquad
 p=a_{x+1},\quad b=\max(p,1-p).
$$

This multiplication is valid because each estimate holds for every starting distribution, including the one induced at the later interval conditional on success at the earlier one. No independence is required. The two intervals here cannot use the same output.

## One common bit and a terminal silence

Return to $0^m1^n0^\ell$ with N and r as above. Set $g=N-d$ and $c=c_r$. For $g=1$ use [the single-deficit proof](SINGLE.md). Assume $g\ge2$. Write $e_0=0$ for $\ell\le m$ and $e_0=1$ for $\ell>m$, so $N=m+n+e_0$. In the rest of the proof take $r=R$ and $c=c_R$ for the sharper bound. The only outside counts are $k=m+1-g$ and $u=n+e_0-g$. Each estimate that uses the index r has excess at least g, so $\max(k,u)/g<r+1$ suffices. Define

$$
 H=\max_s P_s(1^{n-1}0^\ell),\qquad B=\max_s P_s(1^n0^\ell)\le H.
$$

Dropping initial bits can only increase a maximum over starting states. The first 1 ends the initial wait and starts the opposite wait. Depending on H, one of the two waits forces distinct starting states for its shorter suffixes. We will stop the other wait on entering those states. If a required set has more than d distinct members the case is already impossible. If it uses every state there are only immediate entrances.

### If $H\le1/2$

Suppose the full word has probability above c, so $B>c$. For each $1\le j\le m$ select a state s maximizing $P_s(0^j1^n0^\ell)$. Each of these maxima exceeds c. At a selected state let $q=P_s(0)$. The complete suffix requires a first zero and later the opposite wait, and it also requires a first 1 at use $j+1$ followed by the remainder. Thus

$$
 q>c/B,\qquad P_s(0^j1)>c/H\ge1/2.
$$

The m selected states are distinct because different first-one times are incompatible. In a trial for B, stop on the first zero or on entering this set. The number outside is $d-m=n+e_0-g$. When the first zero precedes entrance, its target $n+1$ has excess at least g, so the conditional success probability is at most $c<B$.

* **$\ell\le m$.** There are $n-g$ states outside. For entrance the desired time n also has excess at least g. Apply the entrance estimate with bits interchanged, ignoring all but the first terminal zero. The conditional probability is at most $f_r(q)\le c/q<B$. Indeed $(n-g)/g\le\max(k,u)/g<r+1$, which is precisely the size inequality needed there.
* **$\ell>m$.** There are $n+1-g<n$ states outside. For a skeleton ending in entrance let v be the conditional probability of entering at n ones. Its excess is positive so $v\le1/e$. Put $v=0$ for an immediate start inside. At that exact time the reward $P_s(0^\ell)$ is at most $q-c/H$, since $0^j1$ is incompatible with $0^\ell$ and both begin with zero. Earlier entrance still needs a 1 and earns at most $1-q$. Later entrance misses the target. The conditional probability is at most

$$
 v(q-c/H)+(1-v)(1-q)
 =(1-2v)(1-q)+2v\frac{1-c/H}{2}<B.
$$

Indeed $1-q<1-c/B\le B$ by $B(1-B)\le c$, and $(1-c/H)/2\le1/4<B$. The weights are nonnegative because $v\le1/e<1/2$.

All the cases give a strict upper bound below B. Taking a start attaining B and averaging over the finitely many paths and immediate entrances gives a contradiction.

### If $H>1/2$

For each $1\le j<n$, select a state maximizing $P_s(1^j0^\ell)$. Each maximum is at least H by dropping initial ones. These $n-1$ states are distinct because different first-zero times are incompatible. If $\ell>m$, also select a state z maximizing $h=P_z(0^\ell)$. Since $h\ge H$, this is an additional distinct state. Stop on the first 1 or on entering the selected set. Outside there are $d-(n-1+e_0)=m+1-g$ states. If the start lies outside and a tick precedes entrance, its target time $m+1$ has excess at least g, so the conditional bound is c.

At z, when included, the required 1 must occur in at most $m+1\le\ell$ more uses, or it has already been missed. The conditional probability of this 1 and then the required terminal silence is at most $(1-h)h\le1/4$.

On entrance to any of the other selected states s put $A=P_s(1^n0^\ell)$. The selected shorter wait and this wait are incompatible and both start with 1. Thus $a_s\ge H+A$. At exactly m zeros the reward is A. Earlier it is at most $(1-H-A) B\le(1-H-A)H$ because a zero is still needed before the full opposite wait. Later it vanishes. On a skeleton ending in entrance let v be the conditional probability of entering at m. Since $m+1-g<m$, this has positive excess, so $v\le1/e$. An immediate start inside has $v=0$. The conditional success probability is at most

$$
 v A+(1-v)(1-H-A)H\le\max\{(1-H)/e,(1-H)H\}\le1/4.
$$

The middle bound maximizes an affine function of A at the endpoints of $[0,1-H]$. This finishes the three-run proof.
