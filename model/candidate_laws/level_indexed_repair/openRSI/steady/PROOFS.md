# Complete proofs for steady pairs of clocks

These are the proofs of the statements in [Can three clocks fail together when any two agree?](README.md). The definitions of a timing, of the spread $S(w)$, of a steady word and of $S_{K,q}(N)$ are given [there](README.md#what-the-observers-record-and-compare). A letter stands for an observer and a position of the word for an event. Theorems 1 to 4 and Proposition 5 are stated in the main note, and the numbering of the lemmas continues from there.

Contents: [Notation](#notation) · [Two letters](#two-letters) · [Timings and cycles](#timings-and-cycles) · [Words with large spread](#words-with-large-spread) · [Ratios around a cycle of letters](#ratios-around-a-cycle-of-letters) · [Proof of Theorem 2](#proof-of-theorem-2) · [Proof of Proposition 5](#proof-of-proposition-5) · [Proof of Theorem 3](#proof-of-theorem-3) · [Proof of Theorem 4](#proof-of-theorem-4) · [Small values](#small-values)

## Notation

Throughout, $w=w_1w_2\cdots w_N$ is a word of length $N\ge2$ over an alphabet of $K$ letters, and $W,X,Y,Z$ denote letters. An *interval* of $X$ is a pair $(i,j)$ of positions $i < j$ with $w_i=w_j=X$ and no $X$ between them. The interval $(i,j)$ *contains* $(i',j')$ if $i\le i'$ and $j'\le j$. Consecutive intervals of $X$ that lead from the position $a$ to the position $b$ are *covered* by consecutive intervals of $Y$ that lead from $a'$ to $b'$ if $a'\le a$ and $b\le b'$.

The pair of positions $h$ and $h+1$ with $1\le h < N$ is called the *gap* $h$. The interval $(i,j)$ lies *over* the gap $h$ if $i\le h < j$. The gap then lies *under* the interval. Over each gap there is at most one interval of each letter.

For $X\ne Y$ let $R_{XY}$ be the largest quotient $u/v$ such that some $u\ge1$ consecutive intervals of $X$ are covered by $v\ge1$ consecutive intervals of $Y$. If there are no such intervals, put $R_{XY}=0$. Clearly $R_{XY}\le N$.

## Two letters

**Lemma 6.** Let $u$ be the projection of $w$ onto two letters $X$ and $Y$.

* (a) The word $u$ is steady if and only if $R_{XY}R_{YX}\le1$.
* (b) The word $u$ has a timing in which the intervals of $X$ have equal length and the intervals of $Y$ have equal length if and only if $R_{XY}R_{YX} < 1$.

**Proof.** Suppose that $u$ has a timing with spreads at most $1+\delta$. Let $p_X,p_Y$ be the lengths of the shortest intervals. We may assume that $R_{XY}$ and $R_{YX}$ are positive, so both letters have intervals. If $m$ consecutive intervals of $X$ are covered by $n$ consecutive intervals of $Y$, then $mp_X < (1+\delta)np_Y$. The inequality is strict because different letters stand at different positions. Hence $R_{XY} < (1+\delta)p_Y/p_X$, and in the same way $R_{YX} < (1+\delta)p_X/p_Y$. The product is less than $(1+\delta)^2$. This proves one direction of (a) for $\delta\to0$ and of (b) for $\delta=0$.

Conversely let $R_{XY}R_{YX}\le1$. Choose $p_X,p_Y > 0$ with $R_{XY}\le p_Y/p_X$ and $R_{YX}\le p_X/p_Y$. We look for a number $s$ such that the times $s+ip_X$ for the occurrence number $i$ of $X$, called $X_i$, and $jp_Y$ for the occurrence number $j$ of $Y$, called $Y_j$, are in the weak order given by $u$. The conditions are $s\ge jp_Y-ip_X$ if $Y_j$ precedes $X_i$, and $s\le j'p_Y-i'p_X$ if $X_{i'}$ precedes $Y_{j'}$. So $s$ exists if for all such $i,j,i',j'$ the *shift condition* holds:

```math
(i'-i)\,p_X\le(j'-j)\,p_Y .
```

If $i' > i$, the order is $Y_j,X_i,X_{i'},Y_{j'}$. So $i'-i$ consecutive intervals of $X$ are covered by $j'-j$ consecutive intervals of $Y$, and the shift condition follows from $R_{XY}\le p_Y/p_X$. If $j' < j$, the order is $X_{i'},Y_{j'},Y_j,X_i$, and the shift condition follows from $R_{YX}\le p_X/p_Y$. If $i'\le i$ and $j'\ge j$, it is clear. Add $\delta h$ to the time of position $h$ and let $\delta\to0$. This gives timings with spreads arbitrarily close to $1$.

If $R_{XY}R_{YX} < 1$, we can choose $p_X,p_Y$ with strict inequalities. Then the shift condition is strict in all cases, since $i'=i$ and $j'=j$ cannot both hold, and there is an $s$ for which all times are in strict order. $\square$

So pairwise steadiness is decided by integer arithmetic. A steady word over two letters can fail to be 1-balanced for two reasons. Two events can be arbitrarily close, as in `ABBAAB`, where the product of the two ratios is $1$. A letter can also begin late, as in `AAAABAB`, where both ratios are $0$. Part (a) of Proposition 5 allows the first and excludes the second. In `AAAABAB` a full progression of B would need a period of at least three periods of A because of the first four letters, and of at most two because of the last four.

## Timings and cycles

Let $r\ge1$ and let $x=(x_X)$ be positive numbers, one for each letter. We say that $w$ is *feasible for* $r$ *with* $x$ if there are real numbers $t_1\le t_2\le\dots\le t_N$ such that

```math
x_X\le t_j-t_i\le r\,x_X\qquad\text{for each letter }X\text{ and each interval }(i,j)\text{ of }X\text{.}
```

In this case $S(w)\le r$. To see this, replace $t_h$ by $t_h+\delta h$ and let $\delta\to0$.

Let $G$ be the following weighted directed graph on the vertices $1,\dots,N$. For $1\le h < N$ there is an arc $h+1\to h$ of weight $0$. For each interval $(i,j)$ of $X$ there are a *lower arc* $j\to i$ of weight $-x_X$ and an *upper arc* $i\to j$ of weight $rx_X$. An arc $a\to b$ of weight $c$ stands for the condition $t_b-t_a\le c$. A real function $t$ on the vertices of a weighted directed graph that satisfies these conditions for all arcs is called a potential. We use a well-known fact, see [Boyadzhiyska, Isaak and Trenk, Theorem 1](https://doi.org/10.1016/j.dam.2019.06.021).

**Lemma 7.** A finite weighted directed graph has a potential if and only if it has no cycle of negative weight. In particular, $w$ is feasible for $r$ with $x$ if and only if $G$ has no cycle of negative weight.

Here a cycle visits no vertex twice. Consider a cycle of $G$. It crosses each gap equally often in both directions. Only upper arcs go to the right. This gives the *gap rule*: over each gap the cycle has at least as many upper arcs as lower arcs.

We identify an arc with its interval. If the lower and the upper arc of the same interval of $X$ are on the cycle, then the cycle consists of these two arcs and has the weight $(r-1)x_X\ge0$. We call all other cycles *proper*. In a proper cycle a lower arc and an upper arc over the same gap belong to different letters.

**Hosts.** Consider a proper cycle. We go through the gaps from left to right and assign to each lower arc over the gap an upper arc over the same gap, its *host* at this gap. Different lower arcs get different hosts. A lower arc keeps its host as long as both lie over the gap. If the host ends before the lower arc, or if a new lower arc begins, we choose a new host among the upper arcs over the gap that are not in use. By the gap rule there are always enough. So a lower arc $e$ has a sequence of hosts $f_1,\dots,f_m$, and each gap under $e$ lies under one of them. We distinguish two types.

* The lower arc $e$ is of *type I* if some host of $e$ contains $e$. We choose one such host and assign $e$ to it.
* The lower arc $e$ is of *type II* if no host of $e$ contains $e$. Then $m\ge2$, each of $f_1,\dots,f_{m-1}$ ends strictly inside $e$, and $f_m$ begins strictly inside $e$.

**Lemma 8.** In a proper cycle each upper arc is a host of at most $K$ lower arcs of type II.

**Proof.** Let $f$ be an upper arc and let $e$ be a lower arc of type II with host $f$. If $f$ is not the last host of $e$, then $f$ is the host of $e$ at the last gap under $f$. This holds for at most one $e$. If $f$ is the last host of $e$, then the left end of $f$ lies strictly inside $e$, and $e$ belongs to one of the $K-1$ letters different from the letter of $f$. Each of these letters has at most one interval of this kind. $\square$

**Payments.** To show that a proper cycle has weight at least $0$, we let the upper arcs *pay* for the lower arcs. Each lower arc of a letter $X$ has to receive at least $x_X$ in total. If each upper arc of each letter $Y$ pays at most $rx_Y$, the weight of the cycle is nonnegative.

**Proper covers.** Let $e$ be an interval of $X$. A *proper cover* of $e$ is a set of intervals of letters different from $X$ such that each of them lies over a gap under $e$, each gap under $e$ lies under one of them, and none of them contains $e$. By construction the hosts of a lower arc of type II form a proper cover. We write $i_Y$ for the number of intervals of $Y$ in it. If a proper cover of $e$ consists of intervals of one letter $Y$ only, these are consecutive and cover $e$. This gives the *bound for covers by one letter*:

```math
R_{XY}\ge1/i_Y .
```

**Lemma 9.** Let $T_1,T_2\ge1$, and let $x$ be positive numbers with the following two properties.

* Condition (P): $R_{XY}x_X\le T_1x_Y$ for all letters $X\ne Y$.
* Condition (H): for each proper cover of each interval of each letter $X$, the number $x_X$ is at most $T_2$ times the sum of $i_Yx_Y$ over all letters $Y$ of the cover.

Then $w$ is feasible for $r=(K-1)T_1+KT_2$ with $x$.

**Proof.** Consider a proper cycle. A lower arc of $X$ of type I is paid by the host to which it is assigned. An upper arc of $Y$ contains at most $R_{XY}$ intervals of the letter $X$. So for arcs of type I it pays at most the sum of $R_{XY}x_X$ over the $K-1$ letters $X\ne Y$, which is at most $(K-1)T_1x_Y$. A lower arc of type II receives $T_2x_Y$ from each of its hosts of the letter $Y$, for all $Y$. By (H) this is enough. By Lemma 8 an upper arc of $Y$ pays at most $KT_2x_Y$ in this way. $\square$

If a proper cover consists of intervals of one letter $Y$, then (H) with $T_2=T_1$ follows from (P) and the bound for covers by one letter, because $x_X\le i_YR_{XY}x_X\le T_1i_Yx_Y$. So only proper covers with at least two letters need attention.

## Words with large spread

This section proves Theorem 1. Let $g=K-q\ge1$ and name the letters $U_0,\dots,U_g$ and $Z_1,\dots,Z_{q-1}$. For $k,n\ge2$ let $E_{K,q}(k,n)$ be the word

```math
U_0\quad U_1^kU_2^k\cdots U_g^k\quad U_{g-1}\cdots U_2U_1\quad U_0\quad Z_1^nU_g\quad Z_2^nZ_1\quad Z_3^nZ_2\quad\cdots\quad Z_{q-1}^nZ_{q-2}\quad U_0\quad Z_{q-1}.
```

For $q=2$ the part after the second $U_0$ is $Z_1^nU_gU_0Z_1$. The length of the word is

```math
N=gk+g+3+(q-1)(n+1).
```

For three letters, with $U_0=A$ and $U_1=B$ and $Z_1=C$, this is the word $E_{3,2}(k,n)=AB^kAC^nBAC$. Its first interval of $A$ contains all short intervals of $B$. Its second interval of $A$ is covered by one interval of $B$ and one interval of $C$, and that interval of $B$ contains all short intervals of $C$.

**Lemma 10.** If $r=S(E_{K,q}(k,n))$, then the *forced inequality* holds:

```math
r^{g+1}\sum_{i=0}^{q-1}\Big(\frac r{n-1}\Big)^i\ \ge\ k^{g-1}(k-1).
```

**Proof.** Take a timing in which all spreads are at most $\rho$, where $\rho > r$. Let $u_i$ and $z_i$ be the lengths of the shortest intervals of $U_i$ and $Z_i$.

* For $1\le i < g$ there is an interval of $U_{i-1}$ that contains $U_i^k$ and the later single $U_i$, so $ku_i\le\rho u_{i-1}$. There is an interval of $U_{g-1}$ that contains $U_g^k$, so $(k-1)u_g\le\rho u_{g-1}$. Hence $k^{g-1}(k-1)u_g\le\rho^gu_0$.
* The last interval of $U_g$ contains $Z_1^n$. The interval of $Z_i$ that begins with the last letter of the block $Z_i^n$ contains $Z_{i+1}^n$. So $(n-1)z_1\le\rho u_g$ and $(n-1)z_{i+1}\le\rho z_i$, which gives $z_i\le(\rho/(n-1))^iu_g$.
* The last interval of $U_0$ is covered by the last interval of $U_g$ together with those intervals of $Z_1,\dots,Z_{q-1}$ that begin with the last letter of a block. So $u_0\le\rho(u_g+z_1+\dots+z_{q-1})$.

These inequalities give the forced inequality with $\rho$ in place of $r$. Let $\rho\to r$. $\square$

**Lemma 11.** For any $q$ letters there is a timing of the projection of $E_{K,q}(k,n)$ onto these letters in which each letter has intervals of equal length.

**Proof.** A set of $q$ letters misses one of the $q+1$ letters $U_0,U_g,Z_1,\dots,Z_{q-1}$. So it is enough to delete one of these letters and to place all others exactly periodically. Let $\eta > 0$ be small compared with $1/(k+n)$.

*Deleting* $U_0$. Give the letters $U_1,\dots,U_g$, $Z_1,\dots,Z_{q-1}$, in this order, the periods $1,\eta,\eta^2,\dots$. Put the last occurrences of $U_{g-1},\dots,U_1$, in this order, at negative times that are much closer to $0$ than the smallest period. Put the $k$ other occurrences of each of these letters $1,2,\dots,k$ periods earlier. Let $p$ be the period of $U_g$, and put $U_g$ at the times $-(j-\frac12)p$ for $j=1,\dots,k$ and at $c_1=\frac12p$. Let $p'$ be the period of $Z_1$, and put $Z_1$ at the times $c_1-(j-\frac12)p'$ for $j=1,\dots,n$ and at $c_2=c_1+\frac12p'$. Continue in the same way with $Z_2$ around $c_2$, and so on. Each block $U_{i+1}^k$ falls between the last two occurrences of $U_i$, the block $Z_1^n$ falls between $0$ and $c_1$, and each block $Z_{i+1}^n$ falls between $c_i$ and $c_{i+1}$, because in each case the period of the letter in the block is so much smaller. So the order is that of the word.

*Deleting* $U_g$. Put $U_0$ at $-\Lambda,0,\Lambda$ with a large number $\Lambda$, and $U_1,\dots,U_{g-1}$ before $0$ as in the first case. All occurrences of $Z_1,\dots,Z_{q-1}$ come after the second $U_0$. Place these letters relative to each other as in the first case. Then shift them together so that $\Lambda$ lies strictly between the last two of their occurrences. If $\Lambda$ is large enough, all of them lie after $0$.

*Deleting* $Z_i$. All occurrences of $U_g,Z_1,\dots,Z_{i-1}$ now precede those of $Z_{i+1},\dots,Z_{q-1}$. Put $U_0$ at $-\Lambda,0,\Lambda$, place $U_1,\dots,U_g,Z_1,\dots,Z_{i-1}$ as in the first case, and place $Z_{i+1},\dots,Z_{q-1}$ as in the second case. If $i=q-1$, the last group is empty. For large $\Lambda$ the order is again that of the word. $\square$

**Proof of Theorem 1.** Choose $\beta$ with $g/(g+1) < \beta < 1$ and put $n=\lceil N^\beta\rceil$. Let $k$ be the largest integer for which $E_{K,q}(k,n)$ has length at most $N$. Then $k=(1-o(1))N/g$. Repeat the last letter of the word until the length is $N$. The proofs of both lemmas remain valid, because the additional occurrences of $Z_{q-1}$ can be placed periodically at the end. So the new word is q-wise steady, and its spread $r$ satisfies the forced inequality. If $r > N^{g/(g+1)}$, we are done. Otherwise $r/(n-1)\to0$, the sum in the forced inequality tends to $1$, and $r^{g+1}\ge(1-o(1))(N/g)^g$. $\square$

**Remark 12 (three letters, exact value).** For three letters the forced inequality is $r^2(1+\frac r{n-1})\ge k-1$, and $S(E_{3,2}(k,n))$ is exactly the solution $r$ of the corresponding equation if this solution is at least $1$. To see this, take the shortest lengths $c=1$, $b=(n-1)/r$ and $a=(k-1)(n-1)/r^2$ for $C,B,A$, and let the last interval of $B$, the last interval of $C$ and the first interval of $A$ be $r$ times as long. The last interval of $A$ then has the length $a=rb+rc$. For example, $S(E_{3,2}(75,40))\approx7.85$, where $N=120$ and $\sqrt N\approx10.95$.

The largest spread of a word $E_{3,2}(k,n)$ of length $N$ is $\sqrt N-N^{1/4}+O(1)$. Indeed put $m=n-1$. Then $k-1=N-7-m$ and $r^2=N-7-(m+r^3/m)\le N-7-2r^{3/2}$. Since $r\le\sqrt N$, this gives $(r+\sqrt r)^2\le N+\sqrt N\le(\sqrt N+\frac12)^2$ and so $r\le\sqrt N+\frac12-\sqrt r$. The lower bound $\sqrt N-N^{1/4}-1$ of Theorem 3 is proved with these words. For the word with the largest spread it gives $\sqrt r\ge N^{1/4}-O(1)$, and the claim follows.

**Remark 13 (many letters, short words).** In the word

```math
U_1\quad U_2^2U_3^2\cdots U_K^2\quad U_1^2U_2^2\cdots U_{K-1}^2\quad U_K
```

of length $4K-2$ each letter has an interval that contains pairwise disjoint intervals of all other letters. As in the worked example, the word is pairwise steady, and adding the $K$ inequalities shows that its spread is at least $K-1$. The spread is equal to $K-1$: put the positions $2j-1$ and $2j$ at the time $j$, then all lengths are $1$ or $K-1$. Each two-letter projection is a factor of a periodic word $\cdots XXYYXXYY\cdots$. This word lists the integers twice, with the two orders of coinciding points in turn. So the order $K$ of the bound in Proposition 5(a) is correct.

## Ratios around a cycle of letters

If $w$ is pairwise steady, then $R_{XY}R_{YX}\le1$ for all pairs by Lemma 6. If $w$ is steady, the proof of Lemma 6 shows that the product of the ratios around every cycle of letters is at most $1$. For pairwise steady words the following bound holds.

**Lemma 14.** Let $w$ be pairwise steady. For distinct letters $U_1,\dots,U_\ell$ with $\ell\ge2$,

```math
R_{U_1U_2}R_{U_2U_3}\cdots R_{U_\ell U_1}\le(2N)^{\ell-2}.
```

**Proof.** We use induction on $\ell$. The case $\ell=2$ is Lemma 6. Let $\ell\ge3$. We write $R_{ij}$ for the ratio of $U_i$ and $U_j$ and take indices modulo $\ell$. We may assume that no factor is zero. For each $i$ choose a run of $k_i$ consecutive intervals of $U_i$, from the position $a_i$ to the position $b_i$, that is covered by $m_i$ consecutive intervals of $U_{i+1}$, with $k_i/m_i=R_{i,i+1}$. We call it the run $i$. Let $\alpha_j$ and $\omega_j$ be the positions of the first and the last occurrence of $U_j$. Then

```math
\alpha_i\le a_i,\qquad b_i\le\omega_i,\qquad \alpha_{i+1}<a_i,\qquad b_i<\omega_{i+1}.
```

For $j\ne i,i+1$ we say that $U_j$ *spans* the run $i$ if $\alpha_j < a_i$ and $b_i < \omega_j$. Suppose that this holds, and let $m$ be the smallest number of consecutive intervals of $U_j$ that cover the run $i$. By definition $R_{ij}\ge k_i/m$. If $m\ge3$, the $m-2$ inner intervals lie inside the run and are covered by the $m_i$ intervals of $U_{i+1}$. So $R_{j,i+1}\ge(m-2)/m_i$. Since $m\le3(m-2)$ for $m\ge3$, we obtain the two *span bounds*

```math
\begin{aligned}
R_{i,i+1}&\le3R_{ij}R_{j,i+1}&&\text{if }m\ge3,\\ R_{i,i+1}&\le k_i\le2R_{ij}&&\text{if }m\le2.
\end{aligned}
```

Let $U_M$ be the letter with the largest $\alpha_M$. The runs $M-1$ and $M$ both begin at or after $\alpha_M$, so they begin after the first occurrence of every other letter. If $U_{M+1}$ does not span the run $M-1$, then $\omega_{M+1} < b_{M-1}\le\omega_{M-1}$. If $U_{M-1}$ does not span the run $M$, then $\omega_{M-1} < b_M < \omega_{M+1}$. Both cannot be true. So one of the following two cases occurs. We denote by $P$ the product for the cycle without $U_M$. It contains the factor $R_{M-1,M+1}$, and $P\le(2N)^{\ell-3}$ by induction.

*Case 1:* $U_{M-1}$ *spans the run* $M$. We use the span bounds with $i=M$ and $j=M-1$. If $m\ge3$, the product in the lemma is at most $3R_{M-1,M}R_{M,M-1}P\le3(2N)^{\ell-3}$. If $m\le2$, then $R_{M-1,M}R_{M,M+1}\le2R_{M-1,M}R_{M,M-1}\le2$. The other $\ell-2$ factors are at most $N$ each.

*Case 2:* $U_{M+1}$ *spans the run* $M-1$. We use the span bounds with $i=M-1$ and $j=M+1$. If $m\ge3$, the product is at most $3R_{M+1,M}R_{M,M+1}P\le3(2N)^{\ell-3}$. If $m\le2$, it is at most $2R_{M,M+1}P\le2N(2N)^{\ell-3}$.

Since $3\le2N$, the bound $(2N)^{\ell-2}$ holds in all cases. $\square$

## Proof of Theorem 2

The following lemma turns bounds for products around cycles of letters into numbers $x$ that satisfy the conditions of Lemma 9. The proof of Theorem 3 uses it as well.

**Lemma 15.** Let $T\ge1$. Suppose that for each letter $X$ at most one other letter is called bad for $X$. For $Y\ne X$ let $\kappa_{XY}=R_{XY}$ if $Y$ is bad for $X$, and $\kappa_{XY}=\max(R_{XY},1)$ otherwise. If for every cycle of $\ell$ distinct letters, $2\le\ell\le K$, the product of the $\kappa_{XY}$ over successive letters $X,Y$ is at most $T^\ell$, then there are positive numbers $x$ with which $w$ is feasible for $(2K-1)T$.

**Proof.** We take logarithms and apply Lemma 7 to the directed graph on the letters with an arc $Y\to X$ of weight $\log(T/\kappa_{XY})$ for each pair with $\kappa_{XY} > 0$. There are positive numbers $x$ with $\kappa_{XY}x_X\le Tx_Y$ for all $X\ne Y$. Since $R_{XY}\le\kappa_{XY}$, condition (P) holds with $T_1=T$. If a proper cover of an interval of $X$ contains intervals of at least two letters, then one of these letters, say $Y$, is not bad for $X$. Then $x_X\le\kappa_{XY}x_X\le Tx_Y$, and (H) holds with $T_2=T$. For the other proper covers (H) follows from (P). By Lemma 9 the word is feasible for $(2K-1)T$. $\square$

Now let $w$ be pairwise steady and $K\ge3$. Put $\mu=\frac{K-2}{K-1}$ and $T=(2N)^\mu$. For $Y\ne X$ we call $Y$ *bad for* $X$ if there is an ordering $V_1,\dots,V_K$ of all letters with $V_1=Y$, $V_K=X$ and

```math
R_{V_1V_2}R_{V_2V_3}\cdots R_{V_{K-1}V_K}>T^K .
```

**For each** $X$ **at most one letter is bad.** Suppose that $Y\ne Z$ are both bad for $X$. We have $T^K=(2N)^{K-1-1/(K-1)}$. The ordering that begins with $Y$ passes through $Z$. The part from $Z$ to $X$ has $s\ge1$ factors, each at most $N$. So the part from $Y$ to $Z$, which has $\lambda=K-1-s$ factors, has a product larger than $(2N)^{\lambda-1/(K-1)}$. In the same way the other ordering gives a path from $Z$ to $Y$ with $\lambda'$ factors and a product larger than $(2N)^{\lambda'-1/(K-1)}$. Together they form a closed walk with a product larger than $(2N)^{\lambda+\lambda'-2/(K-1)}$. A closed walk can be split into cycles of distinct letters. By Lemma 14 its product is at most $(2N)^{\lambda+\lambda'-2}$. This is a contradiction, since $2/(K-1) < 2$.

**Products around cycles.** Consider a cycle of $\ell$ distinct letters, $2\le\ell\le K$, and the product of the numbers $\kappa_{XY}$ of Lemma 15 over successive letters. We claim that it is at most $T^\ell$. Let $c$ be the number of factors with $\kappa_{XY}=1 > R_{XY}$.

* If $c=0$, the product is at most $(2N)^{\ell-2}$ by Lemma 14, and $\ell-2\le\mu\ell$ since $\ell\le2(K-1)$.
* If $c\ge2$, the product is at most $N^{\ell-2}$, and again $\ell-2\le\mu\ell$.
* If $c=1$ and $\ell\le K-1$, the product is at most $N^{\ell-1}$, and $\ell-1\le\mu\ell$.
* If $c=1$ and $\ell=K$, the factor $1$ belongs to a pair $X,Y$ for which $Y$ is not bad for $X$. The other factors belong to an ordering of all letters that begins with $Y$ and ends with $X$. So their product is at most $T^K$.

By Lemma 15 the word is feasible for $(2K-1)T$. Since q-wise steady words are pairwise steady for $q\ge2$, this proves Theorem 2. $\square$

## Proof of Proposition 5

A letter that occurs only once has no intervals and can be deleted without changing $S(w)$. If fewer than two letters remain, then $S(w)=1$. The bounds do not decrease with $K$. So we may assume that every letter $X$ has a number $N_X\ge2$ of occurrences in $w$. In both parts we use the numbers $x_X=1/N_X$.

### Progressions with coinciding points

Let the assumption of (a) hold, and let $X\ne Y$. The projection of $w$ onto $X$ and $Y$ is a factor of an infinite word that lists two progressions. Let $p_X$ and $p_Y$ be their periods, and let $\tau$ be the distance between the points that belong to the first and the last letter of this factor. All points of the two progressions strictly between these two points belong to the factor. So $(N_X-1)p_X\le\tau\le(N_X+1)p_X$. Since $N_X\ge2$, this gives

```math
\frac{2\tau}{3N_X}\le p_X\le\frac{2\tau}{N_X},
```

and the same holds for $Y$. The numbers $p_X$, $p_Y$ and $\tau$ depend on the pair, but for each pair we get the *period bounds*

```math
\frac{N_X}{3N_Y}\le\frac{p_Y}{p_X}\le\frac{3N_X}{N_Y}.
```

The occurrences of $X$ strictly inside an interval of $Y$ belong to points between the two ends of this interval, possibly to the ends, and all points of the progression of $X$ strictly between the ends are among them. So their number lies between $p_Y/p_X-1$ and $p_Y/p_X+1$. By the period bounds, for each interval of $Y$ the number $n_X$ of occurrences of $X$ strictly inside satisfies the *count bounds*

```math
\frac{N_X}{3N_Y}-1\ \le\ n_X\ \le\ \frac{3N_X}{N_Y}+1 .
```

**Proof of (a).** If $u$ consecutive intervals of $X$ are covered by $v$ consecutive intervals of $Y$, then $up_X\le vp_Y$. So $R_{XY}x_X\le3x_Y$ by the period bounds, and (P) holds with $T_1=3$. Now consider a proper cover of an interval $e$ of $X$ with $i_Y$ intervals of the letter $Y$. We show the *cover bound*

```math
x_X\le15\sum_Yi_Yx_Y .
```

Let $W$ be a letter with the largest $N_W$. If $W=X$, then $x_X\le x_Y$ for all $Y$, and the cover bound is clear. Let $W\ne X$. By the count bounds at least $N_W/(3N_X)-1$ occurrences of $W$ lie strictly inside $e$. Each of them lies strictly inside an interval of the cover or is the right end of an interval of $W$ in the cover. We use the count bounds for the intervals of the cover and obtain

```math
\frac{N_W}{3N_X}\le1+i_W+\sum_{Y\ne W}i_Y\Big(\frac{3N_W}{N_Y}+1\Big)\le5\sum_Yi_Y\frac{N_W}{N_Y},
```

since $N_W/N_Y\ge1$ for all $Y$ and the cover is not empty. This is the cover bound. By Lemma 9 with $T_1=3$ and $T_2=15$ we have $S(w)\le3(K-1)+15K < 18K$. $\square$

### Balanced projections

Let the projections of $w$ onto any two letters be 1-balanced. A finite 1-balanced word over two letters is a factor of a Sturmian word, and Sturmian words are the cutting sequences of lines of irrational slope in the square grid ([Lothaire, Chapter 2](https://doi.org/10.1017/CBO9781107326019)). The points where such a line crosses the vertical and the horizontal lines of the grid form two arithmetic progressions. At most one pair of these points coincides. For a finite factor only finitely many points matter, so we can avoid the coincidence by a small shift of the line. So the assumption of (a) holds, and we can choose the two progressions such that no two of their points coincide. In particular the period bounds and the count bounds hold. Without coincidences we also have the *inside rule*: if $p_X\le p_Y$, then $X$ occurs strictly inside every interval of $Y$. The reason is that an open interval of length $p_Y$ whose ends do not belong to the progression of $X$ contains a point of this progression.

**Proof of (b).** By Lemma 7 it is enough to show that a proper cycle of $G$ for $r=72$ and the numbers $x_X=1/N_X$ has weight at least $0$. Let $W$ be a letter with the largest $N_W$. A letter $X$ is called *light* if $6N_X\le N_W$, and *heavy* otherwise. We fix hosts for the lower arcs of the cycle. We show that they can pay for the lower arcs in such a way that no upper arc of $Y$ pays more than $72/N_Y$.

*Light letters.* Let $e$ be a lower arc of a light letter $X$. By the count bounds the number of occurrences of $W$ strictly inside $e$ is at least

```math
\frac{N_W}{3N_X}-1\ge\frac{N_W}{6N_X}.
```

For each of them, at the position $h$, the host of $e$ at the gap $h-1$ pays $6/N_W$. So $e$ receives at least $1/N_X=x_X$. An upper arc $(a,b)$ of $Y$ is the host of at most one lower arc at each gap. So it pays $6/N_W$ at most once for each occurrence of $W$ at a position $h$ with $a < h\le b$. If $Y\ne W$, all these occurrences lie strictly inside the arc, and if $Y=W$, there is only one. By the count bounds the arc pays at most

```math
\Big(\frac{3N_W}{N_Y}+1\Big)\frac6{N_W}\le\frac{24}{N_Y}.
```

*Heavy letters.* Each lower arc of a heavy letter $X$ is paid by its first host. The cost is $1/N_X < 6/N_W$. Let $f$ be an upper arc of $Y$. If $f$ is the first host of $e$ and does not contain $e$, then $f$ ends strictly inside $e$ and is the host of $e$ at the last gap under $f$. This holds for at most one $e$, and for this arc $f$ pays at most $6/N_W\le6/N_Y$.

Let $e_1,\dots,e_m$ be the lower arcs of heavy letters that have $f$ as their first host and are contained in $f$. Then $f$ is the host of $e_i$ at all gaps under $e_i$. So no two of these arcs lie over a common gap. For two different letters $A$ and $B$ we write $A\preceq B$ if $p_A\le p_B$ holds for the periods of this pair, and we put $A\preceq A$. For any two letters $A,B$ we have $A\preceq B$ or $B\preceq A$. Therefore one of the arcs, say $e_k$ with the letter $A$, has the property that $A\preceq B$ holds for the letters $B$ of at least $(m-1)/2$ of the other arcs. By the inside rule each of these other arcs, and also $e_k$, has an occurrence of $A$ strictly inside or at its right end. These are at least $(m+1)/2$ different occurrences of $A$. Since the cycle is proper, $A\ne Y$, and so all of them lie strictly inside $f$. By the count bounds $(m+1)/2\le3N_A/N_Y+1\le3N_W/N_Y+1$, so that $m\le6N_W/N_Y+1$. For these arcs $f$ pays at most

```math
\Big(\frac{6N_W}{N_Y}+1\Big)\frac6{N_W}\le\frac{42}{N_Y}.
```

Altogether an upper arc of $Y$ pays at most $(24+6+42)/N_Y=72x_Y$. So $w$ is feasible for $72$ with $x$. $\square$

## Proof of Theorem 3

### Lower bound

Let $r_0=\sqrt N-N^{1/4}-1$. If $N\le16$, then $r_0\le1$ and there is nothing to prove. For $N\ge17$ we choose $n$ below, put $k=N-5-n$ and use the word $E_{3,2}(k,n)$, which has length $N$. It is pairwise steady by Lemma 11. Let $r$ be its spread. By Lemma 10,

```math
r^2\Big(1+\frac r{n-1}\Big)\ge k-1=N-6-n .
```

Let $17\le N\le80$ and $n=1+\lceil r_0\rceil$. We write $u=N^{1/4}$, so that $2 < u < 3$ and $r_0=u^2-u-1 > 1$. Then

```math
(N-6-n)-2r_0^2\ge N-8-r_0-2r_0^2=-u^4+4u^3+u^2-3u-9>0,
```

because the polynomial is increasing for $2\le u\le3$ and has the value $5$ at $u=2$. In particular $k\ge2$. If $r < r_0$, the left side of the inequality for $r$ is less than $2r_0^2$, which is a contradiction.

Let $N\ge81$ and $n=1+\lceil N^{3/4}\rceil$. We may assume $r\le\sqrt N$. Then the inequality for $r$ gives $r^2(1+N^{-1/4})\ge N-8-N^{3/4}$. We multiply by $1-N^{-1/4}$ and use $\sqrt N > 8$. With $v=N^{-1/4}\le1/3$ we obtain

```math
r^2\ge N-2N^{3/4}=N(1-2v)\ge N(1-v-v^2)^2,
```

where the last inequality is equivalent to $v^2+2v\le1$. So $r\ge\sqrt N-N^{1/4}-1$. $\square$

### Upper bound

For $N=3$ the spread is $1$. Let $N\ge4$, let $w$ be a pairwise steady word of length $N$ over an alphabet of three letters, and define $L\ge1$, $T$ and $r$ by

```math
N=4L^{10},\qquad T=2L^4,\qquad r=\sqrt N+5T=2L^5+10L^4 .
```

We show that $w$ is feasible for $r$. This proves the bound, because $5T=10(N/4)^{2/5} < 6N^{2/5}$. We use the values $T^2=4L^8$ and $T^3=8L^{12}$ without further mention. In particular $2N\le T^3$.

Let $X,Y,Z$ be the three letters. We call $Y$ *unfit for* $X$ if $R_{YX} > T^2$ or $R_{YZ}R_{ZX} > T^3$, and *fit for* $X$ otherwise.

#### Each letter has a fit letter

Suppose that for each letter $X$ at least one of the two other letters is fit. We use Lemma 15, where the unfit letters are called bad. For two letters the product of the numbers $\kappa$ is at most $T^2$: if $\kappa_{XY}=1 > R_{XY}$, then $Y$ is fit for $X$ and $R_{YX}\le T^2$. For three letters it is at most $2N\le T^3$ by Lemma 14 if no factor has been raised to $1$. It is at most $T^3$ if one factor $\kappa_{XY}$ has been raised, since then $R_{YZ}R_{ZX}\le T^3$. It is at most $N$ if two or three have been raised. So $w$ is feasible for $5T$, and $5T < r$.

#### Some letter has no fit letter

Now let $X$ be a letter for which $Y$ and $Z$ are both unfit. If $R_{YX}\le T^2$ and $R_{ZX}\le T^2$, then

```math
R_{YZ}R_{ZX}\cdot R_{ZY}R_{YX}>T^6=64L^{24}.
```

But $R_{YZ}R_{ZY}\le1$ and $R_{ZX}R_{YX}\le N^2=16L^{20}$. So we may choose the names such that $R_{YX} > T^2$. Then $R_{XY} < 1/T^2$.

If $R_{ZX} > T^2$, $R_{YZ}\le T$ and $R_{ZY}\le T$, we are in Case 1. If $R_{ZX} > T^2$ and one of $R_{YZ}$, $R_{ZY}$ is larger than $T$, we choose the names of $Y$ and $Z$ such that $R_{ZY} > T$. If $R_{ZX}\le T^2$, then $R_{ZY}R_{YX} > T^3$ because $Z$ is unfit, and so $R_{ZY} > T^3/N=2L^2$. In the last two situations

```math
R_{YX}>T^2\qquad\text{and}\qquad R_{ZY}>2L^2 ,
```

and we are in Case 2.

In both cases we fix numbers $x,y,z$ for the letters $X,Y,Z$ and consider a proper cycle of $G$ for $r$ and these numbers. We call a lower arc of $X$ *critical* if it is of type II and has hosts of both letters $Y$ and $Z$. By Lemma 8 each upper arc is a host of at most three lower arcs of type II. Arcs of type I are paid by the host to which they are assigned.

#### Case 1

Here $R_{YX} > T^2$, $R_{ZX} > T^2$, $R_{YZ}\le T$ and $R_{ZY}\le T$. Put $x=\sqrt N$ and $y=z=1$. A critical arc is paid by its first host. This host is different for different critical arcs: if $f$ were the first host of the critical arcs $e$ and $e'$, with $e$ to the left of $e'$, then $f$ would lie over the first gap under $e$ and over a gap under $e'$, and would contain $e$. A lower arc of $X$ of type II that is not critical has $m$ hosts of one letter, and each of them pays $x/m$. A lower arc of $Y$ or $Z$ of type II is paid by its first host.

An upper arc of $Y$ pays at most $R_{XY}x < \sqrt N/T^2 < T$ for arcs of $X$ of type I and at most $R_{ZY}\le T$ for arcs of $Z$ of type I. It pays $\sqrt N$ for at most one critical arc. For each other arc of $X$ of type II it pays $x/m\le R_{XY}x < T$ by the bound for covers by one letter, and for each arc of $Z$ of type II at most $1$. The total is at most $\sqrt N+5T=ry$. By symmetry the same bound holds for an upper arc of $Z$.

An upper arc of $X$ contains at most $N$ intervals of $Y$ and $Z$ and is a host of at most three arcs of type II. It pays at most $N+3\le rx$.

#### Case 2

Here $R_{YX} > T^2$ and $R_{ZY} > 2L^2$. Put $x=\sqrt N$, $y=1$ and

```math
z=T\min\Big(\frac1{R_{ZY}},\frac{\sqrt N}{R_{ZX}}\Big),
```

where the second term is omitted if $R_{ZX}=0$. Then $z < L^2$. We need the *five inequalities*

```math
R_{XY}x\le Ty,\qquad R_{ZY}z\le Ty,\qquad R_{ZX}z\le Tx,\qquad R_{XZ}x\le Tz,\qquad R_{YZ}y\le Tz .
```

* The first one holds since $R_{XY} < 1/T^2$, and the next two hold by the choice of $z$.
* The fourth one is equivalent to $R_{XZ}R_{ZY}\sqrt N\le T^2$ and $R_{XZ}R_{ZX}\le T^2$. The second of these conditions is clear. For the first one, Lemma 14 gives $R_{XZ}R_{ZY}\le2N/R_{YX} < 2N/T^2=2L^2$, and $2L^2\sqrt N=4L^7\le T^2$.
* The fifth one is equivalent to $R_{YZ}R_{ZY}\le T^2$, which is clear, and $R_{YZ}R_{ZX}\le T^2\sqrt N$. We have $R_{YZ}\le1/R_{ZY} < 1/(2L^2)$ and $R_{ZX}\le N$, so $R_{YZ}R_{ZX} < 2L^8\le T^2\sqrt N$.

A critical arc is paid by one of its hosts of the letter $Y$. We have two rules for this. In the first rule each critical arc is paid by its first host of the letter $Y$. In the second rule each critical arc is paid by its last host of the letter $Y$.

**Lemma 16.** For each proper cycle one of the two rules has the property that every upper arc of $Y$ pays for at most one critical arc.

**Proof.** Suppose that under the first rule an upper arc $f$ pays for two critical arcs $e$ and $e'$, with $e$ to the left of $e'$. Then $f$ lies over a gap under $e$ and over a gap under $e'$. So $f$ contains the right end of $e$ and the left end of $e'$. Since $R_{XY} < 1$, no interval of $X$ is contained in $f$. Hence $e$ and $e'$ have a common end point, and $f$ remains the host of $e$ until the right end of $e$. Since $f$ does not contain $e$, it begins strictly inside $e$. As $f$ is the first host of $e$ of the letter $Y$, all earlier hosts of $e$ are intervals of $Z$. They are consecutive and lie over all gaps under $e$ that are to the left of $f$.

Suppose that $Y$ occurs to the left of $e$. Then $e$ is covered by consecutive intervals of $Y$, the last of which is $f$. At least $1/R_{XY} > T^2$ of them are needed. So more than $T^2-2$ of them lie inside $e$ to the left of $f$, and they are covered by the hosts of $e$ of the letter $Z$, of which there are at most $N$. We obtain

```math
R_{YZ}\ge\frac{T^2-2}N=\frac1{L^2}-\frac1{2L^{10}}\ge\frac1{2L^2}.
```

But $R_{YZ} < 1/(2L^2)$ because $R_{ZY} > 2L^2$. So the first occurrence of $Y$ lies strictly inside $e$. The first host of $e$ is an interval of $Z$, so $Z$ occurs to the left of $e$.

Now suppose that in the same cycle also under the second rule some upper arc $f$ pays for two critical arcs $e$ and $e'$, with $e$ to the left of $e'$. These arcs can be different from the previous ones. As before, $e$ and $e'$ have a common end point, and $f$ contains it. So $f$ lies over the first gap under $e'$, and it ends strictly inside $e'$, because it does not contain $e'$. No interval of $Y$ other than $f$ lies over a gap under $e'$ before $f$ ends. As $f$ is the last host of $e'$ of the letter $Y$, all hosts of $e'$ after the end of $f$ are intervals of $Z$. The argument of the previous paragraphs, read from right to left, shows that the last occurrence of $Y$ lies strictly inside $e'$ and that $Z$ occurs to the right of $e'$.

So all occurrences of $Y$ lie between two occurrences of $Z$. Take $u$ consecutive intervals of $Y$ that are covered by $v$ consecutive intervals of $X$, with $u/v=R_{YX} > T^2$. They are covered by at most $N$ consecutive intervals of $Z$. Therefore $R_{YZ}\ge u/N > T^2/N=1/L^2$, which contradicts $R_{YZ} < 1/(2L^2)$. $\square$

For each proper cycle we use a rule with the property of Lemma 16. The other lower arcs of type II are paid as follows. If all $m$ hosts belong to one letter, each of them pays the fraction $1/m$ of the cost. If the hosts belong to two letters and the arc is not critical, then it is an arc of $Y$ or of $Z$, one of its hosts is an interval of $X$, and this host pays everything. We also have $y\le Tx$ and $z < L^2\le Tx$. With the bound for covers by one letter and the five inequalities we see that no host pays more than $T$ times the number of its own letter for an arc of type II that is not critical. The total payments are as follows.

* An upper arc of $Y$ pays at most $R_{XY}x+R_{ZY}z\le2T$ for type I, at most $\sqrt N$ for one critical arc, and at most $3T$ for the other arcs of type II. The sum is at most $\sqrt N+5T=ry$.
* An upper arc of $X$ pays at most $N$ for the arcs of $Y$ of type I, at most $R_{ZX}z\le Tx$ for the arcs of $Z$ of type I, and at most $3Tx$ for type II. The sum is at most $N+4T\sqrt N < rx$.
* An upper arc of $Z$ pays at most $R_{XZ}x+R_{YZ}y\le2Tz$ for type I and at most $3Tz$ for type II. The sum is at most $5Tz < rz$.

So no cycle has negative weight, and $w$ is feasible for $r$. This completes the proof of Theorem 3. $\square$

## Proof of Theorem 4

Let $K=4$, let $w$ be 3-wise steady, and let $T=4\sqrt N$. We show that there are positive numbers $x$ with the following two properties.

* Condition (P4): $R_{XY}x_X\le Tx_Y$ for all letters $X\ne Y$.
* Condition (H4): for each proper cover of each interval of each letter $X$, the number $x_X$ is at most $T$ times the largest of the numbers $i_Yx_Y$ over the letters $Y$ of the cover.

Then Lemma 9 with $T_1=T_2=T$ shows that $w$ is feasible for $7T=28\sqrt N$.

### Systems with maxima

A condition (P4) with $R_{XY}=0$ is always satisfied, and we leave it out. After taking logarithms, the other conditions (P4) and (H4) form a finite system of inequalities

```math
\xi_X\le\max_{Y\in J}(\xi_Y+c_Y),
```

where each inequality has its own letter $X$, its own nonempty set $J$ of letters different from $X$, and its own real numbers $c_Y$. Systems of this kind are equivalent to mean payoff games, see [Akian, Gaubert and Guterman](https://doi.org/10.1142/S0218196711006674). The following lemma is a consequence of the theorem of [Ehrenfeucht and Mycielski](https://doi.org/10.1007/BF01768705) that both players of such a game have optimal positional strategies. We give a short direct proof.

**Lemma 17.** Suppose that a finite system of such inequalities has no real solution. Then there are a nonempty set $V$ of letters and, for each $X\in V$, one inequality of the system with $X$ on the left side, such that the following holds. All letters on the right sides of these inequalities belong to $V$, and in the directed graph on $V$ with an arc $X\to Y$ of weight $c_Y$ for each term $\xi_Y+c_Y$ in the inequality of $X$, every cycle has negative weight.

**Proof.** We remove inequalities as long as the system remains unsolvable. So we may assume that the system becomes solvable if any one of its inequalities is removed.

*No letter is on the left side of two inequalities.* Suppose that $X$ is on the left side of the inequalities $\iota$ and $\iota'$. Let $\xi$ be a solution of the system without $\iota$, and $\xi'$ a solution of the system without $\iota'$. Adding a constant to all components of a solution gives a solution, so we may assume $\xi_X=\xi'_X$. Let $\zeta_Y=\max(\xi_Y,\xi'_Y)$ for all $Y$. The right side of each inequality is monotone. So $\zeta$ satisfies each inequality that holds for both $\xi$ and $\xi'$. It satisfies $\iota$ because $\xi'$ does and $\zeta_X=\xi'_X$, and it satisfies $\iota'$ because $\xi$ does and $\zeta_X=\xi_X$. So $\zeta$ solves the whole system, a contradiction.

Now consider the directed graph on all letters with the arcs $X\to Y$ of weight $c_Y$ given by the remaining inequalities. Let $F$ be the set of letters that are not on the left side of an inequality. Let $V$ be the set of letters from which one can reach neither a letter of $F$ nor a cycle of nonnegative weight. If $V$ is not empty, it has the required properties, because no arc leads from $V$ to a letter outside $V$.

Suppose that $V$ is empty. Choose a maximal set of pairwise disjoint cycles of nonnegative weight, and let $F'$ be the union of $F$ and the sets of letters on these cycles. From every letter one can reach $F'$, because every cycle of nonnegative weight meets one of the chosen cycles. For each letter $X\notin F$ we choose one arc $X\to\sigma(X)$: the arc of the chosen cycle if $X$ is on such a cycle, and the first arc of a shortest path to $F'$ otherwise. In the directed graph of these arcs the only cycles are the chosen ones. By Lemma 7 there are real numbers with $\xi_X\le\xi_{\sigma(X)}+c_{\sigma(X)}$ for all $X\notin F$. They solve the system, a contradiction. $\square$

### The directed graph of letters

Suppose that (P4) and (H4) have no positive solution. Lemma 17 gives a set $V$ of letters and one inequality for each $X\in V$. We pass from sums to products. Let $D$ be the directed graph on $V$ with the arcs of the lemma. An arc $X\to Y$ gets the weight $R_{XY}$ if the inequality of $X$ is of the form (P4), and the weight $1/i_Y$ if it is of the form (H4). Then the *product rule* holds: the weights around each cycle of length $\ell$ in $D$ have a product larger than $T^\ell$.

If the inequality of $X$ is of the form (H4) and only one letter $Y$ occurs in the proper cover, then $1/i_Y\le R_{XY}$ by the bound for covers by one letter. We replace the weight by $R_{XY}$ and treat the inequality as one of the form (P4). This preserves the product rule. An arc is called a *ratio arc* if it comes from (P4), and a *cover arc* if it comes from (H4). So each letter of $V$ has either a single outgoing ratio arc or at least two outgoing cover arcs.

Let $Q$ be a set of at most three letters that have intervals. Since $w$ is 3-wise steady, there is a timing of the projection of $w$ onto $Q$ with all spreads at most $2$. Let $p_X$ be the length of the shortest interval of $X$ in this timing. Then we have the *calibration bounds*

```math
R_{XY}\,p_X\le2p_Y,\qquad p_X\le2\sum_Yi_Yp_Y
```

for different letters $X,Y$ in $Q$, and for each proper cover of an interval of $X$ by intervals of letters in $Q$.

*The set* $V$ *has four letters.* Suppose that $V$ has at most three letters, and use the calibration bounds with $Q=V$. From each letter $X\in V$ we follow its ratio arc or the cover arc to the letter $Y$ with the largest $i_Yp_Y$. In the second case the cover contains intervals of at most two letters. So the weight of the arc is at most $4p_Y/p_X$ in both cases. We arrive at a cycle whose product is at most $4^\ell\le T^\ell$, in contradiction to the product rule.

The letters that can be reached from a given letter $X\in V$ also form a set with the properties of $V$. So this set consists of all four letters, and $D$ is strongly connected.

*Each cycle has exactly one cover arc, and its length is 3 or 4.* The weight of a cover arc is at most $1$, and the weight of a ratio arc is at most $N$. Since $T^2 > N$, a cycle with at least as many cover arcs as ratio arcs violates the product rule. A cycle of ratio arcs only has a product of at most $(2N)^{\ell-2}$ by Lemma 14, and this is at most $(16N)^{\ell/2}=T^\ell$ for $\ell\le4$. So each cycle has at least one cover arc and more ratio arcs than cover arcs. Since $\ell\le4$, the claim follows.

*Exactly one letter has cover arcs.* Every path of ratio arcs ends at a letter with cover arcs, because there is no cycle of ratio arcs. So there is at least one such letter. Suppose that there are at least two. We write $X\Rightarrow X'$ for letters $X,X'$ with cover arcs if some cover arc from $X$, followed by ratio arcs (possibly none), leads to $X'$. Since $D$ is strongly connected, this relation has a cycle with at least two distinct letters. The paths of ratio arcs that lead to different letters have no common letter, because each letter on them has only one outgoing arc. So we obtain a cycle in $D$ with at least two cover arcs, a contradiction.

*The shape of* $D$. Let $X$ be the letter with cover arcs. From every other letter the ratio arcs lead to $X$. There is no cycle of length $2$, so no letter at the end of a cover arc from $X$ has its ratio arc to $X$. Some letter $W$ has its ratio arc to $X$. Since $X$ has at least two cover arcs, they lead to the two other letters. We call these $Y$ and $Z$. They do not both have their ratio arcs to each other. So the names can be chosen such that $D$ has the cover arcs $X\to Y$ and $X\to Z$, the ratio arcs $Z\to W$ and $W\to X$, and one more ratio arc:

* case (i): the arc $Y\to W$,
* case (ii): the arc $Y\to Z$.

### The contradiction

Let $e$ be the interval of $X$ in the inequality (H4) that belongs to $X$, and let $\mathcal C$ be its proper cover. It consists of $i_Y\ge1$ intervals of $Y$ and $i_Z\ge1$ intervals of $Z$.

**Step 1. With suitable names,** $R_{ZX}\le8i_Z$. We use the calibration bounds for the three letters $X,Y,Z$. We have $p_X\le2i_Yp_Y+2i_Zp_Z$. If $p_X\le4i_Zp_Z$, then $R_{ZX}\le2p_X/p_Z\le8i_Z$. Otherwise $p_X\le4i_Yp_Y$. In case (i) we exchange the names of $Y$ and $Z$. In case (ii) the cycle $X\to Y\to Z\to W\to X$ and the product rule give

```math
\frac{R_{YZ}}{i_Y}>\frac{T^4}{N^2}=256 .
```

So $2p_Z\ge R_{YZ}p_Y\ge256i_Yp_Y\ge64p_X$, and $R_{ZX}\le2p_X/p_Z < 1$.

In both cases $X\to Z\to W\to X$ is a cycle of $D$. By the product rule we have the *main inequality*

```math
R_{ZW}R_{WX}>T^3i_Z=64N^{3/2}\,i_Z .
```

Since both factors are at most $N$, each of them is larger than $64\sqrt N$.

We choose a run of $k_0$ consecutive intervals of $Z$ from $a_0$ to $b_0$ that is covered by $m_0$ consecutive intervals of $W$, with $k_0/m_0=R_{ZW}$. We also choose a run of $k_1$ consecutive intervals of $W$ from $a_1$ to $b_1$ that is covered by $m_1$ consecutive intervals of $X$, with $k_1/m_1=R_{WX}$. As in the proof of Lemma 14, a letter spans a run if it occurs both before and after the run.

**Step 2.** $X$ **does not span the first run.** Otherwise let $m$ be the smallest number of consecutive intervals of $X$ that cover it. Then $k_0/m\le R_{ZX}\le8i_Z$. If $m\ge3$, the inner intervals of $X$ give $(m-2)/m_0\le R_{XW}\le1/R_{WX}$, so $k_0\le8i_Zm\le24i_Z(m-2)\le24i_Zm_0/R_{WX}$. This means $R_{ZW}R_{WX}\le24i_Z$, which contradicts the main inequality. If $m\le2$, then $R_{ZW}\le k_0\le16i_Z$ and $R_{ZW}R_{WX}\le16i_ZN$, which also contradicts the main inequality.

**Step 3.** $Z$ **does not span the second run.** Otherwise let $m$ be the smallest number of consecutive intervals of $Z$ that cover it. Then $k_1/m\le R_{WZ}\le1/R_{ZW}$. If $m\ge3$, the inner intervals of $Z$ give $(m-2)/m_1\le R_{ZX}\le8i_Z$, so $k_1R_{ZW}\le m\le3(m-2)\le24i_Zm_1$. This means $R_{WX}R_{ZW}\le24i_Z$, a contradiction to the main inequality. If $m\le2$, then $R_{ZW}\le2/k_1\le2$, a contradiction.

**Step 4. The interval** $e$ **contains at least** $\frac12R_{WX}$ **intervals of** $W$. By Step 2 all occurrences of $X$ are to the right of $a_0$, or all are to the left of $b_0$. The two cases are exchanged if the word is reversed, and all properties used in this section are invariant under reversal. So let all occurrences of $X$ be to the right of $a_0$. The second run is covered by intervals of $X$, so $a_1$ is to the right of an occurrence of $X$ and hence to the right of $a_0$. So $Z$ occurs to the left of $a_1$. By Step 3 all occurrences of $Z$ are to the left of $b_1$. Some interval of $Z$ lies over a gap under $e$. So $Z$ occurs to the right of the left end of $e$.

Let $n_1$ be the number of intervals of $W$ in the second run that end to the left of $e$. If $n_1 > 0$, these intervals are covered by consecutive intervals of $Z$. The number of intervals of $Z$ is at most $N$, so $n_1\le NR_{WZ}\le N/R_{ZW}$. By the main inequality this is less than $R_{WX}/64$. At most one interval of $W$ has the left end of $e$ strictly inside. Since $k_1\ge R_{WX}$, at least $\frac{63}{64}R_{WX}-1$ intervals of the second run begin to the right of the left end of $e$.

If $b_1$ is to the left of the right end of $e$, all these intervals lie in $e$. Suppose that $b_1$ is to the right of $e$. Then $W$ occurs on both sides of $e$. It occurs to the left because intervals of $W$ cover the first run and $a_0$ precedes all occurrences of $X$. So $e$ is covered by consecutive intervals of $W$. At least $1/R_{XW}\ge R_{WX}$ of them are needed, and at least $R_{WX}-2$ of them lie in $e$. Since $R_{WX} > 64$, the claim of Step 4 follows in both cases.

**Step 5. Conclusion.** No interval of $\mathcal C$ contains an interval of $W$. For the intervals of $Z$ this follows from $R_{WZ}\le1/R_{ZW} < 1$. For the intervals of $Y$ we use the product rule. In case (i) the cycle $X\to Y\to W\to X$ gives $R_{YW}R_{WX} > T^3$, so $R_{YW} > T^3/N > 1$ and $R_{WY} < 1$. In case (ii) the cycle of length $4$ gives $R_{YZ}R_{ZW} > T^4/N=256N$, and $R_{WY}R_{YZ}R_{ZW}\le2N$ by Lemma 14, so $R_{WY} < 1$.

For each interval of $W$ inside $e$ consider an interval of $\mathcal C$ that lies over its first gap. This interval ends strictly inside the interval of $W$. So different intervals of $W$ inside $e$ give different intervals of $\mathcal C$. By Step 4, $i_Y+i_Z\ge\frac12R_{WX}$, and one of $i_Y$ and $i_Z$ is at least $\frac14R_{WX}$.

* If $i_Z\ge\frac14R_{WX}$, then $R_{ZW}R_{WX}/i_Z\le4R_{ZW}\le4N < T^3$. This contradicts the main inequality.
* If $i_Y\ge\frac14R_{WX}$, then in case (i) $R_{YW}R_{WX}/i_Y\le4N < T^3$, and in case (ii) $R_{YZ}R_{ZW}R_{WX}/i_Y\le4N^2 < T^4$. Both contradict the product rule.

So (P4) and (H4) have a positive solution, and Theorem 4 is proved. $\square$

## Small values

The program [check.py](check.py) goes through all pairwise steady words over three letters in exact arithmetic. With the argument below it gives these values of $S_{3,2}(N)$.

| Number of events | Largest spread | Attained by |
|---|---|---|
| $N\le8$ | at most $1+10^{-30}$ | |
| $N=9$ | $(1+\sqrt5)/2$ | `ABBCCAABC` and `ABBCCAACB` only |
| $N=10$ | $2$ | `ABBCCAABBC` only |
| $N=11$ | $2$ | several words |

The word "only" is meant up to renaming the letters and reversing the order. The case $N=11$ needs the run `python3 -IBS check.py 11`. The word `ABBCCAABBCC` is pairwise steady and contains the worked example as a factor, so its spread is at least $2$. If we require that any two letters are exactly periodic together, the largest spread is at most $1+10^{-30}$ for $N\le9$. It lies between $1.1914$ and $1.1915$ for $N=10$ and between $1.4756$ and $1.4757$ for $N=11$.

**The value for nine events.** Let $\varphi=(1+\sqrt5)/2$, so that $\varphi^2=\varphi+1$. Take a timing of one of the two words with all spreads at most $r$, and let $a,b,c$ be the lengths of the shortest intervals of A, B and C. In both words an interval of A contains disjoint intervals of B and C, an interval of B contains disjoint intervals of A and C, and an interval of C contains an interval of A. So $ra\ge b+c$, $rb\ge a+c$ and $rc\ge a$. We add these inequalities with the weights $\varphi,1,\varphi$ and obtain

```math
r(\varphi a+b+\varphi c)\ \ge\ (1+\varphi)a+\varphi b+(1+\varphi)c=\varphi(\varphi a+b+\varphi c).
```

So $r\ge\varphi$. On the other hand put the nine positions at the times $0,0,\varphi,\varphi,\varphi^2,\varphi^2,\varphi^3,\varphi^3,\varphi^3$. In both words the intervals of A have the lengths $\varphi^2,\varphi$, those of B have the lengths $\varphi,\varphi^2$, and those of C have the lengths $1,\varphi$. So the spread is $\varphi$ for both words. The program shows that every other pairwise steady word with nine positions has a spread of at most $1.618$, which is smaller than $\varphi$.

The proofs were checked by independent readings with AI tools. Review by people is still to come.
