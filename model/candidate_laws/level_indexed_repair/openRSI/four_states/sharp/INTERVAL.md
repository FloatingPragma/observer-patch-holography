# Exact interval exclusions for 0100101 and 0110111

[Run the verifier](interval.py) with `python3 -IBS interval.py`. It checks five cases by subdividing boxes of **real** suffix probabilities. The certificates are the explicit bounds below and a deterministic recursive covering, with integer arithmetic throughout. No optimizer, stored search tree or numerical tolerance is needed.

Let $x=1024/3125=(4/5)^5$. Let $T_0,T_1$ be nonnegative four-by-four matrices with row-stochastic sum. For a binary word $W$ write $T_W$ for the product of its output matrices. Let $q_i(z)$ be the probability, from state $z$, of the entire suffix at position $i$ of the specified word, using positions 0 through 6. Write $h_i$ for a maximizing state, $M_i=q_i(h_i)$, and suppose that $M_0>x$. By the one-step recursion and row sums,
$$
x<M_0\le m=M_1\le u=M_2\le t=M_3\le b=M_4\le M_5\le M_6\le1.
$$

The first five suffixes are pairwise incompatible in each word. If $i<j<5$ have a common owner, they must agree on their first $j-i$ letters. Otherwise the initial block of length $j-i$ at $i$ costs probability at least $M_i/M_j$ and is disjoint from suffix $j$. This gives $M_i\le M_j(1-M_j)\le1/4<x$. Inspection leaves only $(0,3),(2,3)$ for 0100101 and $(0,3),(1,2)$ for 0110111. There must be a collision among five suffixes on four states. For the first word the two pairs cannot occur together because that would require a collision of 0 and 2. For the second, either or both pairs can survive this test.

We name the four states A, B, C, D independently of their numerical labels. In both words $h_0$ is A, $h_1$ is C, $h_4$ is B. The first five owners in order are

| Word | Digits | States | Verifier | Leaves |
|---|---|---|---|---:|
| 0100101 | 01203 | A C D A B | first, 0 | 3779 |
| 0100101 | 01223 | A C D D B | first, 1 | 1157 |
| 0110111 | 01203 | A C D A B | second, 0 | 2633 |
| 0110111 | 01102 | A C C A B | second, 1 | 106 |
| 0110111 | 01123 | A C C D B | second, 2 | 549 |

Each state has a probability $p_z=q_6(z)$ of emitting 1. Put
$$
a=q_3(\mathrm A),\qquad d=q_3(\mathrm D),\qquad v=q_3(\mathrm C),\qquad c=b(1-b).
$$
One of $a,d$ is $t$ as specified by the fourth owner. Write $\ell$ for the other value.

## Three rules for reading the checks

**Disjoint prefixes.** If a suffix starting at $i$ begins with a block of $k$ letters, the chance of the block is at least $q_i/M_{i+k}$. Disjoint blocks allow addition of these lower bounds. For example both words have $q_3\le b(1-p_z)$ since suffix 3 begins with 0. At B we have $p_{\mathrm B}\ge b$ since suffix 4 begins with 1. Hence $q_3(\mathrm B)\le c$. At B we also have $q_1(\mathrm B)\le c$ by separating the first three letters of suffix 1 from suffix 4. In particular
$$
q_3(\mathrm B)+r p_{\mathrm B}\le\max(r,c+rb),\qquad r\ge0.
$$

**Scores.** A score $q_i+r q_j$ after a common block of length $k$ from state $z$ has unconditional expectation $q_{i-k}(z)+r q_{j-k}(z)$. Failure to emit that block scores zero. Thus this expectation cannot exceed the block probability times the largest score at any destination. We usually use the upper bound one for the block probability. When the destination is the source itself, we can multiply that destination's score by a better bound on block probability while retaining one at all other destinations.

**Returns.** Define
$$
F(y,k)=\max_{0\le s\le1}(1-s)(y+sk)
=\begin{cases}y&y\ge k,\\(y+k)^2/(4k)&y<k.\end{cases}
$$
It is nondecreasing in both arguments. This is `corner` in the code. Suppose the suffix at $i$ is $WWY$ and the first letter of $Y$ differs from that of $W$. Let $j=i+|W|$, $k=i+2|W|$. From a source $S$ let $H$ be the total probability of emitting $W$ and $s=T_W(S,S)$. Expanding the contribution of a return once gives
$$
q_i(S)=s^2q_k(S)+\sum_{z\ne S}T_W(S,z)(q_j(z)+s q_k(z)).
$$
Since $q_k(S)\le1-H$, the right side is bounded by $s^2(1-H)+(H-s)\max_{z\ne S}(q_j(z)+s q_k(z))$. For fixed $s$ maximize this affine expression at $H=s$ or $1$. At $s$ it is at most $4/27$. Therefore whenever $q_i(S)>x$, some other state $z$ satisfies $F(q_j(z),q_k(z))\ge q_i(S)$. This calculation does not require $S$ to own index $j$.

For both words apply this at A with $i=0,j=3,k=6$. The destination B is impossible. Indeed $q_3+s p_{\mathrm B}\le\max(s,c+sb)$ there, and
$$
(1-s)\max(s,c+sb)\le\max(1/4,b(2-b)^2/4)\le8/27<x.
$$
Consequently
$$
\max\{F(v,p_{\mathrm C}),F(d,p_{\mathrm D})\}>x.
$$
In the score test with the same block, A itself contributes at most $F(a,r)$ after multiplication by the probability of the block, because it starts with 0 and the score at A is $a+r p_{\mathrm A}$.

## 0100101

The suffixes at indices 0 through 6 are `0100101`, `100101`, `00101`, `0101`, `101`, `01`, `1`. We have $u\le t<1-x$ because the owner of index 3 also owns either 0 or 2. The box coordinates are $(b,u,t,\ell,v)$.

At C, $p_{\mathrm C}\ge m/u$ and $p_{\mathrm C}\le1-v/b$. In particular $v\le b(1-x/u)$ and $m\le u(1-v/b)$. Write $n=b$ if $b>1-x$, otherwise $n=0$. Then $q_5(\mathrm A)\ge n$. Indeed if $b>1-x$, a maximizer of suffix 5 cannot own 1, 2 or 4, all incompatible with 5, so it must be A.

The verifier uses upper bounds on $p_z$ from
$$
\begin{aligned}
1-p_{\mathrm A}&\ge\max(n,x/m,x/u,a+x/b,a/b),\\
1-p_{\mathrm D}&\ge\max(u/t,u/b+d,d/b),\\
1-p_{\mathrm C}&\ge v/b.
\end{aligned}
$$
For the terms with sums, at A use blocks 0100 and 0101, and at D use 00 and 0101. In the code `pA,pD` are lower bounds on the **zero** probabilities. Bounds on $q_4$ at A and D are $p_{\mathrm A},p_{\mathrm D}$. At C use $\min(b,1-(m+v)/b)$ by disjoint blocks 100, 0 and 101.

Apply the return rule again to D at $i=2$ with $W=0$. The score at B cannot work since $F(q_3(\mathrm B),b)\le F(c,b)\le8/27$. Thus
$$
\max\{F(a,q_4(\mathrm A)),F(v,q_4(\mathrm C))\}\ge u.
$$

The remaining tests use four scores. In each row the lower bound on the expectation must be at most the largest destination bound. Let $L_A=\min(u p_{\mathrm A},1-a-x/b)$ and $L_D=\min(u p_{\mathrm D},1-d-u/b)$. These bound $q_1$ by the same disjoint blocks as above together with the initial 1. In the C entries we may use any upper bound on $p_{\mathrm C}$ from above.

| Source and block | Score | Lower bound | A | D | C | B |
|---|---|---|---|---|---|---|
| A, 0 | $q_1+r q_6$ | $x+rn$ | $(u+r)p_{\mathrm A}$ | $(u+r)p_{\mathrm D}$ | $m+r p_{\mathrm C}$ | $c+r$ |
| A, 0 | $q_1+r q_4$ | $x+ra$ | $L_A+r p_{\mathrm A}$ | $L_D+r p_{\mathrm D}$ | $m+r(1-(v+m)/b)$ | $c+rb$ |
| A, 010 | $q_3+r q_6$ | $x+ra$ | $\min(a+r p_{\mathrm A},F(a,r))$ | $d+r p_{\mathrm D}$ | $v+r p_{\mathrm C}$ | $\max(r,c+rb)$ |
| D, 0 | $q_3+r q_4$ | $u+rd$ | $a+r p_{\mathrm A}$ | $F(d,r)$ | $v+r q_4(\mathrm C)$ | $c+rb$ |

At $r=0$ B cannot be the active term in any of the four rows, since $c=b(1-b)\le1/4<x$. The table retains the B bounds for the weighted scores.

For the D entry of the last row, $(1-p_{\mathrm D})(d+r q_4(\mathrm D))\le F(d,r)$ since $q_4(\mathrm D)\le p_{\mathrm D}$. For the second row at C the expression is affine in $m$ at fixed upper bound for $b$. Its maximum uses the upper endpoint of $m$ when that bound exceeds $r$, otherwise $x$.

## 0110111

The suffixes are `0110111`, `110111`, `10111`, `0111`, `111`, `11`, `1`. Define $w=q_2(\mathrm C)$ and $f=q_2(\mathrm D)$. In mode 0, $f=u$ and $a=t$. In modes 1 and 2, $w=u<1-x$, since C owns indices 1 and 2. Then $a=t$ in mode 1 and $d=t$ in mode 2. The last box coordinate $j$ is $w$ in mode 0 and $f$ otherwise. The full coordinate list is $(b,u,t,v,\ell,j)$.

The prefix rule gives the following inequalities at each state, suppressing its argument.
$$
\begin{aligned}
q_1/u,\ q_2/t &\le p_z\le1-q_3/b,\\
q_1/t+(q_2+q_3)/b &\le1 &&\text{from 11, 10 and 0},\\
(q_1+q_2+q_3)/b+q_4&\le1 &&\text{from 110, 10, 0 and 111},\\
(q_2+q_3)/b+q_5&\le1 &&\text{from 10, 0 and 11}.
\end{aligned}
$$
We also have $q_1/b+q_4\le p_z$ and $q_2/b+q_5\le p_z$ by using only the blocks starting with 1. In particular $q_2(\mathrm B)+q_3(\mathrm B)\le c$.

Here are the bounds used for the initial intersection of each box.
$$
\begin{aligned}
v &\le \min\{b(1-x/u),b(1-x/t)-w\},&
w&\le b(1-x/t)-v,\\
f&\le t(1-d/b),&
d&\le b(1-f/t),\\
x<m&\le\min\{u(1-v/b),b-w-v,t(1-(w+v)/b)\}.
\end{aligned}
$$
Use $p_{\mathrm C}\le1-v/b$, $p_{\mathrm D}\le1-d/b$ and
$$
p_{\mathrm A}\le\min\{1-x/m,1-x/b-a,1-a/b\},
$$
where the middle term uses 0110 and 0111 at A. The code names this last upper bound `p`.

In modes 1 and 2 apply the return rule at C with $i=1,W=1$. The destination B has $q_2+q_3\le c\le1/4$, hence
$$
\max\{F(t p_{\mathrm A},a),F(f,d)\}>x.
$$

Before testing scores from A and C, the code bounds $q_5(\mathrm C)$ and $q_5(\mathrm D)$ directly. For each $s$ among $0.1,0.2,\ldots,0.7$ define
$$
K_s=\max\{a+s p_{\mathrm A},v+s p_{\mathrm C},d+s p_{\mathrm D},s,c+sb\}.
$$
This bounds $q_3+s q_6$ at every state. Emitting 1 from $z$ gives $q_2(z)+s q_5(z)\le p_z K_s$. Take $J_z=\min(1,\min_s((p_z K_s-q_2(z))/s))$ at C and D. A negative upper bound excludes the box.

For the following table put $S_r(y,k)=y+r(1-(k+y)/b)$. This bounds $y+r q$ whenever $(k+y)/b+q\le1$. Also let $g=q_1(\mathrm D)$, so $0\le g\le\min(m,b-f-d)$. By the one-step recursion and row sums, each lower bound must be at most the largest entry among the four destination columns.

| Source and block | Score | Lower bound | A | C | D | B |
|---|---|---|---|---|---|---|
| A, 011 | $q_3+r q_6$ | $x+ra$ | $\min(a+r p_{\mathrm A},F(a,r))$ | $v+r p_{\mathrm C}$ | $d+r p_{\mathrm D}$ | $\max(r,c+rb)$ |
| A, 0 | $q_1+r q_4$ | $x+ra$ | $\max(b,r)p_{\mathrm A}$ | $S_r(m,v+w)$ | $S_r(g,f+d)$ | $c+rb$ |
| A, 01 | $q_2+r q_5$ | $x+ra$ | $\max(b,r)p_{\mathrm A}$ | $\min(S_r(w,v),w+rJ_C)$ | $\min(S_r(f,d),f+rJ_D)$ | $\max(r,c+rb)$ |
| C, 1 | $q_2+r q_3$ | $x+rw$ | $t p_{\mathrm A}+ra$ | $w+rv$ | $f+rd$ | $c\max(1,r)$ |

For the third row at B, use $q_2/b+q_5\le1$ with $q_5(\mathrm B)\ge q_4(\mathrm B)=b$ since 11 is a prefix of 111. For the second and third rows at A use the two inequalities with right hand side $p_z$. In `score`, maximize $S_r(y,k)$ by replacing $b$ by its upper endpoint and $k$ by its lower endpoint, then choosing the upper endpoint of $y$ if the coefficient of $y$ is positive and the lower otherwise.

## Integer covering argument

All lower and upper endpoints are in units $1/N$ with $N=10^7$. The threshold is represented exactly. The initial closed boxes use the ranges $[x,1]$ for $b,u,t$ and $[0,1]$ otherwise, with the improvements already given from common ownership. In the first word all coordinates except $b$ are at most $1-x$. In the second word modes 1 and 2 take $u\le1-x$. Bounds use $x\le u\le t\le b$, each individual suffix probability at most its maximum, and the inequalities above.

Each probability coordinate in the program has lower and upper integer endpoints denoted with a lower-case and an upper-case letter. Thus `a,A` bound $a$, independently of the state name A. The upper endpoint of $f$ is `G`. The variable `m` holds an upper bound, and the lower bound on $m$ is $x$. The function `cap` uses $c\le1/4$ and replaces it by the tighter upper bound at the lower endpoint of $b$ when that endpoint exceeds $1/2$.

Integer division rounds lower bounds down. Upper bounds are rounded up by the ceiling function or by subtracting a rounded-down term. Scores are compared after multiplication by $N^2$. For example, if $P$ bounds $N p_z$ from above, $K$ bounds $N^2 K_s$ from above, $R=Ns$ and $Y$ bounds $N q_2(z)$ from below, then
$$
N q_5(z)\le\left\lceil\frac{PK-Y N^2}{RN}\right\rceil.
$$
Every denominator is positive on boxes reaching that operation. The slopes used in the two tables belong to $\{0,0.2,0.3,\ldots,1,1.5,2,3\}$. Testing a finite subset is sufficient because violation of any one necessary inequality excludes a box.

A positive return code in `first` or `second` records an inconsistent bound, a failed return test or a failed score inequality. A zero return code forces subdivision. The algorithm splits a widest weighted coordinate at its integer midpoint, retaining both closed children and their common face. The coordinate weights are $(5,5,5,3,5)$ and $(2,2,2,1,2,1)$ respectively, with ties broken by lowest index. Changing the splitting strategy can change the counts. The validity of a successful covering only uses the tests at its leaves and the coverage of both children. If an unresolved box cannot be split strictly inside its selected coordinate, verification fails. Exhaustion of the stack with every leaf excluded covers all real probabilities in the initial box. The five checks use 8,224 leaves altogether and exclude every owner assignment in the opening table.
