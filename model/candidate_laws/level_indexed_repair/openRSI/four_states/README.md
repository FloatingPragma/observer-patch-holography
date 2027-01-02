# How well can a four-state clock reproduce a binary record?

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · 2 January 2027 · partial solution.** An observer asks for the same binary output repeatedly. A classical machine has four internal states and a single time-independent stochastic rule. It can correlate its output with its change of state. There is no external sequence of instructions.

**Update.** [The sharp bound](sharp/README.md) improves this theorem to 1024/3125 and settles the four-state comparison at complexity five. The earlier proof and results remain below.

**Theorem.** If no four-state machine can produce the specified finite word with certainty, the largest probability with which any such machine can produce the word is
$$
P_4(w)\le 4/11<1/e.
$$

This proves the uniform part of the question for four states. For the [measured example](RECORDS.md), P learns the phase of a payment rhythm from seven answers. Even allowing an arbitrary starting distribution after calibration, the probability of matching the next 57 is at most $1/1296$. A four-state clock can match the comparison rhythm exactly.

[Enumeration](analytic.py) · [Independent arithmetic and enumeration](audit.py) · [Observer replay](records.py)

## How the proof works

Five incompatible future records must share four possible starting states. Two of the records therefore attain their best chances from the same state. Advance both by a common block. The probability needed for their two continuations forces a second state to produce very specific answers. Applying this test again gives the bound. The finite part reduces a strict counterexample to 11 assignments on four words. The last exclusions are inequalities, with no numerical optimization.

We use the one-tick argument of [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752) and the finite obstruction method of [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178). The weighted two-suffix test below developed from our work on distinguishing records by their possible continuations. Here the new restrictions concern which state can pass the shifted test and what the next shift costs. The elementary estimate $e<11/4$ follows by bounding the tail starting at $1/3!$ by a geometric series of ratio $1/4$.

Define $D(w)$ to be the least number of states that suffice for certainty. For nonnegative four-by-four matrices $T_0,T_1$ with row-stochastic sum, let $T_h(a,b)$ be the probability of emitting $h$ and moving from $a$ to $b$. Write $q_i=T_{w_i}\dots T_{w_{n-1}}\mathbf 1$ for the probabilities of the suffixes of a word $w$ of length $n$, and $q_n=\mathbf 1$. Put $M_i=\max_z q_i(z)$ and use zero-based indices. Then $M_i\le M_{i+1}$. A pure starting state maximizes success for fixed matrices, so $P_4(w)=\max_{T_0,T_1}M_0$. We assume $M_0>x=4/11$ and seek necessary conditions.

## The finite list

The deterministic complexity $D(w)$ is the least $j\ge1$ for which $w[j:]$ occurs earlier in $w$, counting the empty suffix. Indeed any machine achieving certainty may fix one positive initial choice and one positive transition at each state. The resulting path has positive probability and gives the word. Repetition of a state before emissions $i,j$ forces the suffix at $j$ to occur at $i$. Conversely that occurrence lets a deterministic path on positions $0,\dots,j-1$ loop back to $i$ after position $j-1$, even when occurrences overlap. The first $D(w)$ suffixes are therefore pairwise prefix-incompatible.

Success on a whole word implies success on each factor. Its machine may start the factor in the distribution induced at that time. Thus retain a shortest factor with $D>4$, and complement labels if necessary to begin with 0. Its one-letter truncations at both ends have complexity at most four, so prepending one state gives $D=5$. It has $5\le n\le17$. Otherwise the deterministic generators of the prefix and suffix of length $n-1$ agree on the $n-2\ge16$ overlapping symbols. Their paired states, offset by one step, have at most 16 possibilities. The common part covers a repeated pair, including the state after its last symbol, so the generators continue to agree. The prefix generator would produce the whole word.

Testing the suffix formula gives the following 16 possibilities.

```text
00001    000110    001011    001110    010011   010100
011100   0011000   0011010   0100101   0101110  0110010
0110111  0111010   00010000  01110110
```

### The one-tick obstruction

For completeness, consider paths through the first 1, at step 5 for `00001`. Decompose each finite path by following the last departure from the initial state, then the last departure from its target, until a 1 is emitted. This gives a skeleton of $k\le4$ distinct pre-output states. Prior to the final departure at each such state, the path inserts an ordered list of first returns by 0 edges avoiding the earlier skeleton states. The decomposition and its inverse are unique. If $F_i(z)$ is the generating function of these allowed first returns by length with path probability weights, the first-tick series for a fixed skeleton is a positive constant times $z^k\prod_i(1-F_i(z))^{-1}$. Each $F_i(1)<1$ because the remaining direct skeleton has positive probability and avoids returning.

For $U$ uniform on the $k$-coordinate simplex, put $G=\sum U_i F_i$. Expanding the series gives $\prod_i(1-F_i)^{-1}=\mathbb E(1-G)^{-k}$ by the elementary moments $\mathbb E\prod_iU_i^{m_i}=(k-1)!\prod_i m_i!/(k-1+\sum_i m_i)!$. For each $U$ normalize at $z=1$. With $r=G(1)>0$, the excess length is the sum of independent positive jumps of law $G/r$ with independent count of mass $\binom{k+m-1}{m}(1-r)^k r^m$ at $m$. The case $r=0$ has no excess. Since $5-k>0$, any fixed infinite jump list hits the required length at most once, at $1\le m\le5-k$. Maximizing each mass at $r=m/(k+m)$ and testing these ten pairs gives at most $(4/5)^5$. Multiplying back by the normalizing weights $(1-G(1))^{-k}$ before taking the simplex average and summing over skeletons costs at most the probability of an eventual tick, at most one. This excludes the one-tick word.

## Who owns each suffix?

Choose a maximizing state $h_i$ for every nonempty suffix, breaking ties arbitrarily. Only this assignment matters.

Say a state owns the indices it maximizes. At most two of the first five indices can have the same owner, since each costs more than $x$ on mutually exclusive events. There is either one collision pair and four owners among the first five, or two pairs and three owners.

For two incompatible suffixes $i<j$, let $r$ be their first differing offset. For any state $z$,

$$
\frac{q_i(z)}{M_{i+r+1}}+\frac{q_j(z)}{M_{j+r+1}}\le1. \tag{1}
$$

Each term is at most the probability of its initial block of length $r+1$ and these events are disjoint. If $r<j-i$ and $z=h_j$, then $q_i(z)\le M_j(1-M_j)\le1/4$. In particular, two suffixes with such a mismatch cannot have the same owner. This rule applies to **all** nonempty suffixes. For a pair $i<j<5$ with common owner $v$, let $p=j-i$ and $k=j+p$. Then $w[i:]=WWY$, $w[j:]=WY$, where $W$ has length $p$ and $Y=w[k:]$ is nonempty. The three suffixes $WWY,WY,Y$ are mutually incompatible. Indeed if $Y$ were a prefix of either of the others, its symbols would be forced by the repetition of $W$, making $WY$ a prefix of $WWY$.

## The shifted witness

Put $t=M_j$, $u=1-x-t$ and $\lambda=(t-x)/(x-u)>0$. Here $0\le u< x$. Consider

$$
F(z)=q_j(z)+\lambda(q_j(z)+q_k(z)),\qquad
H=x+\lambda(x+t)=t+\lambda(1-x).
$$

At $v$ the disjointness of the three suffixes gives $F(v)\le H$. Emit $W$ from $v$ and score $F$ at the resulting state, with zero on failure. Its unconditioned expectation is $M_i+\lambda(M_i+t)>H$. Thus some $z\ne v$ has $F(z)>H$. In particular

$$
q_j(z)>x-\lambda u=\frac{x^2-tu}{x-u}\ge3/11,\qquad
q_j(z)+q_k(z)>1-x. \tag{2}
$$

The first inequality uses $q_j+q_k\le1$. For the final inequality of the first bound use $u(t-3/11)\le(1-x-3/11)^2/4=x(x-3/11)$. The sum estimate uses $q_j(z)\le t$.

These tests restrict each such witness $z$.

* It cannot own two first-five indices, since neither could be $j$ and $2x+3/11=1$.
* Each index $s$ it owns, including those beyond the first five, must be prefix-compatible with $j$ or $k$, by the second part of (2).
* Suppose $s$ is incompatible with $j$ at offset $r$. If $s>j$, then $r\ge s-j$ by (1) and $q_j(z)>1/4$. If $s<i$, then $r\ge i-s$. Otherwise (1) yields $q_j(z)\le1-M_s/M_i<1-2x=3/11$, using $M_i\le1/2$.
* A single state cannot witness two pairs whose shifted sets $\{j,k\}$ are mutually incompatible across the sets. The two sums in (2) would add to more than one.

## Two further tests when every state owns a first-five suffix

**An intermediate shift.** Suppose the witness owns $i<s<j$, $w_s\ne w_j$, and $\ell=j+s-i<5$. Suppose the first difference between $s$ and $\ell$ occurs at offset less than $\ell-s$. These conditions are impossible.

Indeed $M_s\le t(1-q_j(z))<8t/11$ by the opposite first labels, so $t>1/2$. Since the first $s-i$ letters coincide at $i,j$, emitting this common block from $v$ and scoring $q_s+q_\ell$ gives expectation $M_i+t>19/22$. Here and below unsuccessful block outputs score zero. At $z=h_s$ the score is below $8/11$ by (2) and disjointness from $j$. Every other state except $h_\ell$ owns a distinct first-five suffix, so its score is below $1-x$. Thus more than half the probability must reach $h_\ell$ on the block. By (1) its $q_s$ is at most $1/4$. At every other state $q_s\le M_s<8t/11<56/121$. Hence $M_i<1/8+28/121<4/11$, a contradiction.

**Another shift after a run.** Suppose $j=i+1$, $k=j+1$ is owned by the witness $z$, $\ell=k+1<5$, and $w_k\ne w_\ell$. These conditions are also impossible.

Let $b=M_k$ and set
$$
a=x-\frac{(t-x)(b-t)}{x+2t-1}.
$$
From $F(z)>H$ and $q_k(z)=b$ we obtain $q_j(z)>a$. Write
$$
r=11(t-x),\quad s=11(b-t),\quad D=1+2r,\quad
A=4D-rs,\quad B=(4+r+s)D.
$$
Then $a=A/(11D)$, $b=B/(11D)$, $a\le x$ and $2A+B-11D=1+3r+2r^2+s>0$. In particular $0<\beta=(b-a)/(a+2b-1)<1$. Set
$$
G=q_k+\beta q_\ell,\qquad J=a+\beta b=b+\beta(1-a-b).
$$
The first letters at $j,k$ agree. If they differed, (1) would give $q_j(z)\le1/4$ at $z=h_k$, contradicting (2). Thus one step from $z$ on the common letter gives expected score $q_j(z)+\beta b>J$.

At $z$, disjointness of $j,k,\ell$ gives $q_\ell(z)\le1-a-b$, so $G(z)\le J$. At a state other than $z,h_\ell$, ownership of a third first-five index gives $q_k+q_\ell<1-x$. There $G\le(1-\beta)b+\beta(1-x)\le J$. At $h_\ell$ put $m=M_\ell$. The opposing first labels imply $q_k(h_\ell)\le m(1-m)$, hence $G(h_\ell)\le(1+\beta)^2/4$.

It remains to check $(1+\beta)^2/4<J$. Put $P=B-A$, $Q=A+2B-11D$. Multiply the difference by $44D Q^2>0$. The polynomial is
$$
4Q(AQ+BP)-11D(Q+P)^2.
$$
Its coefficient rows in ascending powers of $r$, each row in ascending powers of $s$, are

```text
5    14     1     8
44   66   -30    36
145  64  -100    60
222 -52   -12    36
172  16   120
104 144
64
```

Each row is positive for $s\ge0$. For $0\le s\le1$, the constant exceeds the sum of the absolute values of the negative coefficients in its row. For $s=1+u$ with $u\ge0$, expansion in powers of $u$ gives only positive coefficients. As $r\ge0$, this proves the strict inequality and contradicts the required expected score.

## A last-index test and the finite enumeration

Let $E$ be the largest second index of any first-five collision pair. Then $M_E<1-x$ by disjointness from the other index of that pair. In any pair $(i,j)$ let $r$ be the first differing offset. At its common owner, emit the shared block of length $r$ and score $q_{i+r}+q_{j+r}$. The expected score is $M_i+M_j>2x$. If $j+r<E$, both next maxima are at most $M_E$. The shifted suffixes start with opposite labels, so the score at any state is at most $M_E<1-x<2x$, impossible.

Run `python3 -IBS analytic.py` and `python3 -IBS audit.py` in this directory. The second check independently generates deterministic streams from the four output labels and the position of the loop, tests all four-colorings before identifying relabelings, and verifies the tick masses and polynomial coefficients exactly. The first script generates the shortest factors, then assigns owners in order of first appearance among the nonempty suffixes. It rejects disjoint-window conflicts and failures of the last-index test, enumerates the witnesses allowed by (2), and tests the two additional shifts above. The following 11 assignments on four words remain for the arguments below.

| Word | Owner strings $h_0\dots h_{n-1}$ |
|---|---|
| 001110 | 012230, 012231 |
| 010100 | 010120, 010122 |
| 0101110 | 0102210 |
| 0110111 | 0110221, 0110222, 0120311, 0120313, 0120331, 0120333 |

## Four final exclusions

We specify an assignment by its first five digits. A spare state is one owning no first-five index. In each case all suffixes in a disjointness estimate are prefix-incompatible.

### 0101110, owners 01022

The witness for $(3,4)$ is spare. The two paired owners are excluded by (2), and the owner of 1 is excluded by the difference between 1 and 4 at offset $1<3-1$. Thus the spare state has $q_4>3/11$.

Shift $(0,2)$ one step. Some state has $q_1+q_3>2x$. Neither paired owner nor the spare state can do so, since each already allocates more than $3/11$ to 0 or 4. At $h_1$, (1) gives $q_1/M_3+q_3/M_5\le1$. But $M_3\le1/2$ because $h_3=h_4$, so $q_1+q_3\le1-q_1<1-x$. This also fails.

### A common linear bound

Suppose $h_i=h_j$ and $r$ is the length of a shared prefix of these suffixes. Put $t=M_j$. Suppose that at every state
$$
q_{i+r}\le 1/4 + R(1-q_{i+r}-q_{j+r}),\qquad R\ge0. \tag{3}
$$
Emitting the shared prefix from the common owner and taking expectations, including zero scores on failure, gives
$$
x<M_i\le1/4+R(1-M_i-t)\le1/4+R(1-x-t).
$$
With $R=(t-1/4)/x$ this is impossible, because the upper bound is at most $1/4+(3/4-x)^2/(4x)<x$.

### 010100, owners 01012

The spare state $z$ witnesses both $(0,2)$ and $(1,3)$. Indeed $h_4$ is ruled out for each by (1) applied to 2 and 4 or to 3 and 4. Thus $q_3(z)>3/11$ and $q_2(z)+q_4(z)<8/11$. Apply the strict score test $F(z)>x+\lambda(x+M_2)$ for $(0,2)$. It implies $q_2(z)>x$. Since 2 and 3 start with opposite labels, $q_2(z)\le M_3(1-q_3(z))<8M_3/11$.

Use (3) on $(1,3)$ with $r=1$, $t=M_3$, $R=(t-1/4)/x$. At $h_4$, $q_2\le1/4$ by (1). At each paired owner, $q_2\le t$ and $q_2+q_4<1-x$ by the additional index it owns. At $z$ use $q_2(z)<8t/11\le1/4+3R/11$ and $q_2(z)+q_4(z)<8/11$. This establishes (3) everywhere.

### 0110111, owners 01102 or 01203

Apply (3) to $(0,3)$ with $t=M_3$.

For **01102** the witness for $(1,2)$ must be spare, since $q_2(h_4)\le1/4$ by (1). The spare state therefore has $q_2+q_3>1-x$. At it and either paired owner, $q_1+q_4\le1-x$ and $q_1\le t$. At $h_4$, $q_1\le1/4$ by (1) since the first mismatch has offset $2<4-1$. This is (3) with $r=1$ and $R=(t-1/4)/x$.

For **01203**, the witness for $(0,3)$ must be $h_2$. The owner of 4 is excluded by (1), while $h_1$ is excluded by the intermediate shift with $\ell=4$. Thus $q_3(h_2)>3/11$, giving $M_1\le M_2<8t/11$ by opposing first labels, and hence $t>1/2$.

* If $q_1(h_1)+q_4(h_1)\le3/4$, take $r=1$. Every state except $h_4$ has $q_1+q_4\le3/4$ by the assumption or a distinct assignment. At $h_4$, $q_1\le1/4$ by (1).
* Otherwise take $r=2$. Then $q_2(h_1)<1/4$ by disjointness from 1 and 4. At $h_4$ use $q_2\le1/4$ by (1). At the other two states, $q_2+q_5\le3/4$ by $q_3>3/11$ and disjointness of 2, 3 and 5.

In either case (3) holds with $R=4(8t/11-1/4)$. This also contradicts $M_0>x$, because $1/4+4(8t/11-1/4)(1-x-t)$ decreases for $t\ge1/2$ and is already less than $x$ at $1/2$.

### 001110, owners 01223

Here $h_2=h_3=v$. Write $y=M_2\le1/2$, $t=M_3$ and $b=M_4$. Set $y_0=x$ if $y\le2/5$, otherwise $y_0=2/5$. Thus $x\le y_0<y$. Use the shifted witness argument for $(2,3)$ with $y_0$ in place of $x$. This still forces $q_3(z)>3/11$ since the proof of the first part of (2) works because $y_0(y_0-3/11)$ increases and $(1-y_0-3/11)^2/4$ decreases over this range. At $h_0$ and $h_1$ the assigned probability exceeds $x$ and is at most $y$ times the chance of emitting 0. The opposite first labels therefore give $q_3\le1-x/y\le3/11$. Thus the witness must be $z=h_4$.

As in the second shift after a run, put
$$
a=y_0-\frac{(t-y_0)(b-t)}{y_0+2t-1},\quad
\beta=\frac{b-a}{a+2b-1},\qquad J=a+\beta b=b+\beta(1-a-b).
$$
We have $q_3(z)>a$ and $a+b<1$. Also $0<\beta<1$ since
$$
2a+b-1=3y_0-1+(t-y_0)+\frac{(3y_0-1)(b-t)}{y_0+2t-1}>0.
$$
The score $G=q_4+\beta q_5$ after one 1 from $z$ has expectation $q_3(z)+\beta b>J$. At $z$ itself the score is at most $J$ by disjointness of 3, 4 and 5.

For use below, put $u=1-y_0-t$. From $b<1-a$,
$$
a> y_0-\frac{(t-y_0)u}{y_0-u}.
$$
This gives $a>c_0$ whenever $y_0(y_0-c_0)\ge(1-y_0-c_0)^2/4$, by bounding $u(t-c_0)$ by the right-hand side. In particular $a>3/11$ for $y_0=x$, and $a>4/11$ for $y_0=2/5$. At $v$, $G(v)\le1-y-t<3/11$ by disjointness of 2, 3, 4 and 5.

At either $h_0$ or $h_1$ we have $q_4\le c=1-x/y$ by the opposite first labels, and consequently $G\le\beta+(1-\beta)c$. We check that this too is below $J$.

* If $y\le2/5$, then $c\le1/11$ and $y_0=x$. Here $J>(1+\beta)^2/4$ by the polynomial calculation above. For fixed $t$, $\beta$ increases with $b$, since the numerator of its derivative is $3x-1+(t-x)(3t-1)/(x+2t-1)>0$. The upper endpoint $a+b=1$ exists because the slope of $a+b$ in $b$ is $1-(t-x)/(x+2t-1)>0$. At this endpoint the preceding bound becomes $a\ge3/11$. Thus $\beta\le(1-2a)/(1-a)\le5/8$ with $a$ taken at the endpoint. Now
$$
(1+\beta)^2/4-\beta-(1-\beta)c=(1-\beta)((1-\beta)/4-c)>0 .
$$
* If $y>2/5$, then $a>x$, $c\le3/11$. Multiplying $J-\beta-(1-\beta)c$ by $a+2b-1>0$ gives
$$
a^2+ab+b^2-b-c(2a+b-1).
$$
This expression strictly decreases in $c$ and strictly increases in $a$ on $a\ge x$, $b\ge2/5$, $c\le3/11$. At $a=x$, $c=3/11$ it equals $(b-5/11)^2$, proving strict positivity at the actual values.

No state can supply the required score, the final contradiction.

## Scope

The argument gives $P_4(w)\le4/11<1/e$ for every word of deterministic complexity greater than four. [Both comparisons](RECORDS.md#the-one-tick-comparison-on-these-records) hold for the measured slow words at every smaller size. The [sharp four-state proof](sharp/README.md) now attains the threshold $(4/5)^5$. The [five-state result](../five_states/README.md) gives $4/11$. The one-tick comparison at arbitrary complexity remains open.
