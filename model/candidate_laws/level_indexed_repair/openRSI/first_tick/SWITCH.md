# Opposite waits can share the switch

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial solution.** Count m zeros up to a first 1. Count n ones up to the next 0, including that same first 1. For $m,n\ge1$ and $m+n>d$,

$$
P_d(0^m1^n0)\le c_d=\left(\frac d{d+1}\right)^{d+1}<1/e.
$$

The two waits share an output. The [disjoint-factor bound](MORE.md#two-disjoint-waits-of-opposite-kinds) alone would require $m+n>d+1$. At $m+n=d+1$ this proves the requested comparison with the single tick at the same complexity. Indeed the last `10` is unique while the last `0` occurs earlier, so $D(0^m1^n0)=m+n$. The [single tick at use $d+1$](README.md#checks-and-controls) attains $c_d$.

For example `000011110` tests **seven states** with two runs of length four. The proof below gives the stronger bound $c_4=1024/3125$ at seven states. A machine with eight states can produce it with certainty. The result applies also to either bit convention, a specified factor in a longer record and the [two-block encoding](README.md#changing-the-alphabet-of-blocks).

The [three-run extension](#every-binary-record-with-at-most-three-runs) covers all binary words with at most two changes, including cases with a longer final run.

## A bound from one sorted probability

If either run has length at least d, apply the [single-tick bound](README.md#a-conditional-single-tick-bound) to that run and its following bit. Otherwise $2\le m,n<d$. We will prove

$$
P_d(0^m1^n0)\le\max\{c_m,c_{n-1}\}.
$$

Use positive kernels and pass to a limit as in the [first proof](README.md). Sort the d one-use probabilities of a 1 as $p_1\le\dots\le p_d$. Put $p=p_m$, $q=1-p$. Use the [finite weighted bound](SHARP.md#a-finite-weighted-bound)

$$
M_k(\lambda)=\left(\frac{k+\lambda}{k+1}\right)^{k+1},\qquad
f_k(b)=
\begin{cases}
1-b,&0\le b\le1/2,\\
b M_k((1-b)/b),&1/2\le b\le1 .
\end{cases}
$$

We need only the following upper bound on the probability of the second wait, from every state z.

$$
P_z(1^n0)\le B=f_{n-1}(q).
$$

Indeed interchange the bits in the [entrance calculation](MORE.md#two-disjoint-waits-of-opposite-kinds). Stop at the first 0 or on reaching one of the $d-n+1$ states with largest probability of 0. There are $n-1$ states outside. At entrance the probability b of a 0 is at least $1-p_{d-n+1}\ge q$. If we enter after exactly n ones, the desired next output has probability b. The different possible positive delays to a first 0 have total probability at most $1-b$. Conditional on a skeleton ending in entrance, its target time n has positive excess. Weight this time by b and the most likely earlier entrance time by $1-b$. This gives at most $1-b$ for $b\le1/2$ and at most $b M_{n-1}((1-b)/b)$ otherwise, just as in the [finite entrance proof](SHARP.md#short-then-long). Starting in that set gives at most $1-b$ as well. A first 0 before entrance at step $n+1$ has conditional probability at most $c_{n-1}$. The function $f_{n-1}$ decreases to $c_{n-1}$, proving the estimate.

## At the shared output

Return to the first wait. Stop at the first 1 or upon entering the $d-m+1$ states with largest probability of 1 by zero edges. The outside has just $m-1$ states. Conditional on a skeleton ticking before entrance, step $m+1$ has probability at most $c_{m-1}$.

For entrance to the set, use the following rewards as upper bounds on the probability of completing the word.

| Number of zeros through entrance | Upper bound | Reason |
|---|---:|---|
| Exactly m | $B$ | All of $1^n0$ remains to be emitted. |
| Less than m | $qB$ | At least one more zero must be emitted from the entrance state. |
| More than m | $0$ | The prescribed 1 has been missed. |

Starting in the set gives the middle bound. Otherwise condition on one [last-exit skeleton](README.md#a-conditional-single-tick-bound) with $k\le m-1$ states before entrance. In its simplex mixture fix the jump law and the list of positive jump lengths. Reaching the target m uses at most one count, necessarily positive. If no count hits, the bound is $qB$.

* **Count one hits.** Only count zero arrives earlier. For count parameter u the expected payment is at most
  $B(1-u)^k(ku+q)\le B M_k(q)\le B M_{m-1}(q)$.
* **A larger count hits.** Its mass is at most
  $\delta_m=\max_{1\le k<m} B(k,2)$,
  by the [decreasing count maxima](README.md#a-conditional-single-tick-bound). Here $B(k,2)$ denotes the count mass bound in that proof. Even assigning every other count the reward for an early arrival gives at most $B[q+\delta_m(1-q)]$.

Both bounds also dominate $qB$ since $M_{m-1}(q)\ge q$. We now check that each is at most $\max(c_m,c_{n-1})$. This suffices after averaging over jumps and skeletons.

## Two scalar checks

For $p\ge1/2$, $B=p$. The two bounds satisfy

$$
p M_{m-1}(1-p)=p(1-p/m)^m\le c_m,
\qquad p[1-(1-\delta_m)p]\le\frac1{4(1-\delta_m)}\le c_m .
$$

The first maximum occurs at $p=m/(m+1)$. For the last comparison use the following bounds.

| m | Upper bound on $\delta_m$ | Upper bound on $1/[4(1-\delta_m)]$ | Compare with |
|---:|---:|---:|---:|
| 2 | $4/27$ | $27/92$ | $c_2$ |
| 3 | $3/16$ | $4/13$ | $c_3$ |
| 4 | $21/100$ | $25/79$ | $c_4$ |
| 5 through 7 | $1/4$ | $1/3$ | $c_5$ |
| 8 and above | $3/11$ | $11/32$ | $c_8$ |

For the first four rows substitute $k=1,\ldots,6$ as needed into

$$
B(k,2)=2\frac{k+1}{k+2}\left(\frac{k}{k+2}\right)^{k+1}.
$$

For every k this is below $2/e^2<3/11$, since $\log(1+2/k)>2/(k+1)$ by differentiation and $e>65/24$. The last column uses monotonicity of $c_j$.

For $p\le1/2$ use $1/2\le q\le1$. On this interval

$$
B=q^{1-n}(1+(n-2)q)^n/n^n,\qquad
(\log B)''=\frac{n-1}{q^2}-\frac{n(n-2)^2}{(1+(n-2)q)^2}\ge\frac1{q^2}.
$$

For the inequality use $(n-2)q/(1+(n-2)q)\le(n-2)/(n-1)$ and $n(n-2)\le(n-1)^2$. Consequently both $B\exp(q-1)$ and $B[q+\delta_m(1-q)]$ have convex logarithms. For the latter, the logarithm of the linear factor contributes at least $-1/q^2$. Each product is therefore bounded by its endpoint maximum.

At $q=1$ both products equal $c_{n-1}$. At $q=1/2$ the second equals $(1+\delta_m)/4\le1/[4(1-\delta_m)]\le c_m$.
For $m\ge3$ the first bounds $B M_{m-1}(q)$ and gives $1/(2\sqrt e)<c_3$ at $q=1/2$. For $m=2$ keep $M_1(q)=(1+q)^2/4$ instead. The logarithm contributes $-2/(1+q)^2\ge-1/q^2$, so the same endpoint test applies. Its product with B at $q=1/2$ is $9/32<c_2$. This finishes the proof.

## Every binary record with at most three runs

This gives a partial solution by number of changes. For **every word with at most two changes of bit**, $P_d(w)\le c_d$ whenever $D(w)>d$. At $d=D(w)-1$ it therefore satisfies the one-tick comparison at its own deterministic complexity.

One run needs one state. Two runs $0^m1^n$ need $m+1$ states and the first tick suffices for the bound. For three runs consider

$$
w=0^m1^n0^\ell,\qquad m,n,\ell\ge1.
$$

The complexity is $m+n$ if $\ell\le m$ and $m+n+1$ otherwise. Indeed in the first case the terminal zeros occur earlier while the last 1 followed by all those zeros is unique. In the second case the final string of zeros occurs just once and its suffix one shorter already occurs within it. Equivalently, in a deterministic path the first repeated state starts a suffix that matches an earlier segment, and such a match allows the corresponding cycle.

For $d<m+n$ use the shared switch above. It remains to handle **$d=m+n$ and $\ell>m$**. If either m or n is one, the [long gap theorem](SHARP.md) applies, interchanging bits when necessary. Otherwise take $m,n\ge2$ and keep just the first $m+1$ terminal zeros. We show the sharper upper bound $\max(c_m,c_n)$.

Reserve a state z maximizing $h=P_z(0^{m+1})$. Among the other $d-1$ states sort the probabilities of 1 and take the m-th smallest p. Keep $q=1-p$, $B=f_{n-1}(q)$.

**Second wait.** From any starting state the probability of $1^n0^{m+1}$ is at most $\max(B,c_n)$. Stop on the first zero or entrance into the m lowest states of that list together with z. The outside has $n-1$ states. A zero before entrance meets its deadline with conditional probability at most $c_{n-1}$. For entrance to an ordinary member of the set use the previous B bound, dropping all but the first terminal zero. At z the upper rewards are different.

* At exactly n ones the remaining probability is h.
* Earlier, one more 1 is necessary, of probability at most $1-h$, followed eventually by the specified zeros of probability at most h. Use $h(1-h)$.
* Later the reward is zero.

The count-one and larger-count arguments above now give $h M_{n-1}(1-h)$ and $h[1-h+\delta_n h]$. Both are at most $c_n$ by the same two scalar maxima, valid on $0\le h\le1$. Starting at z uses the early bound. This proves the second-wait assertion.

**First wait.** If $B\le c_n$, the second wait alone proves the claim. Otherwise stop at the first 1 or entrance into the highest n states of the list together with z. Now $m-1$ states are outside. On every ordinary entrance use the previous rewards $B,qB,0$. On entrance to z after at most m zeros the first 1 must occur within the next $m+1$ uses. Its probability in that time is at most $1-h$. After the tick and remaining ones the terminal silence costs at most h. For j zeros through entrance this gives

$$
P_z(0^{m-j}1^n0^{m+1})\le hP_z(0^{m-j}1^n)\le hP_z(0^{m-j}1)\le h(1-h)\le1/4.
$$

No independence of the two windows is needed. A later entrance misses the deadline. The previous first-wait proof applies to all other cases. This establishes the bound.

For example at eight states the record `0000111100000` has complexity nine and probability at most $c_4$. Removing its final zero lets eight states produce the whole remaining record with certainty. The [replay](sharp.py) checks the run complexities and the small rational bounds. Words with more changes and no covered factor remain open.
