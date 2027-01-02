# The three-state ceiling at complexity five

Use the notation of the [four-state proof](../four_states/README.md#how-the-proof-works), now with three states. For a fixed machine let $q_i(z)$ be the probability of the suffix from index i, counting from zero, and $h_i$ a state attaining $M_i=\max_z q_i(z)$. We have $M_i\le M_{i+1}$. Suppose $M_0>x=1/4$. For any two incompatible suffixes $i<j$ differing before offset $j-i$ the owners must be distinct. Indeed the shorter initial block through the difference has probability at most $1-M_j$ at $h_j$ and its required continuation at most $M_j$.

On the [sixteen shortest factors](README.md#why-sixteen-words-suffice) only [the one-tick word](TICK.md) and the following six words survive. Here are all possible first five owners, numbered by first appearance. [Check the enumeration](three.py).

| Word | Owners |
|---|---|
| 000110 | 00122, 01122 |
| 001110 | 00112, 00122 |
| 0011000 | 00112 |
| 0101110 | 01022 |
| 010100 | 01012 |
| 0110111 | 01102 |

## 001110 and 0011000

The common owner of 0 and 1 must produce 00 and 01 with probabilities above $x/M_2$ and $x/M_3$ respectively. Thus $M_2+M_3>4x=1$. This contradicts the disjoint suffixes at the common owner of 2 and 3, or of 3 and 4 since $M_4\ge M_2$.

## The return inequality

Suppose a suffix has form $WWY$, with W and Y incompatible, and let S be its owner. Write $a=P_S(W)$ and $p=T_W(S,S)$. Indices j and k start the shorter suffixes $WY$ and Y respectively. Expanding the first return once gives

$$
M_i=p^2q_k(S)+\sum_{z\ne S}T_W(S,z)(q_j(z)+p q_k(z)).
$$

The first term is at most $p^2(1-a)$. The remaining sum is bounded by $a-p$ times the largest displayed score away from S. Maximize this affine bound over $p\le a\le1$. At $a=p$ it is at most $4/27$. At $a=1$ it equals $1-p$ times that largest score. Thus if $M_i>x$, some other state must have
$$
(1-p)(q_j+p q_k)>x .
$$

## 0101110

Call the owners A, C, A, B, B. Use $W=01$ at A. Let $t=M_2$, $u=M_3$, so $t\le u\le1/2$ because B owns 3 and 4. At a state other than A with probability z of emitting zero, $q_2\le uz$ and $q_4\le3/4-z$. The latter holds because each such state owns another suffix starting with 1 incompatible with 4. Also $z\le1/2$. At C use $M_1\le t(1-z)$ and at B use $M_3+M_4\le1-z$. Consequently

$$
(1-p)(q_2+p q_4)\le(1-p)(z/2+p(3/4-z)).
$$

For $p\ge1/2$ the right side is at most $3p(1-p)/4$. For $p\le1/2$ it is at most $(1-p)(1+p)/4$. This contradicts the return inequality.
## 000110

Here $h_3=h_4=C$, $c=M_3$, $s=M_4$, $c+s\le1$ by disjointness. Shifting the common owner 0,1 or 1,2 along zeros yields a state with $q_2+q_3>1/2$. For zero chance $z$ the sum is at most $cz+s(1-z)\le s$, forcing $s>1/2$. At C use $z\le1-s-c$ and $q_3=c$ to get $q_2+q_3\le c(2-s-c)\le1-s<1/2$. Elsewhere $z>x/c$ since every other state owns some starting zero, so $q_2+q_3\le s-(s-c)/(4c)\le s-(2s-1)/(4(1-s))\le1/2$.

## 010100

The owners are ACACB through index 4. Denote the zero chances at A,B,C by $a,e,c$ respectively, with generic notation $e_z$. Put
$$
m=M_1,\quad t=M_2,\quad u=M_3,\quad b=M_4,\quad U=u/(1-c),\quad W=q_4(A).
$$
Then $u\le U\le b\le e$ and $m+u\le1-c$, so $c<1/2$. Also $U>1/[4(1-c)]\ge c$. At all states $q_3(z)\le b(1-e_z)$. At A and B, $e_z\ge L=\min(a,e)$ implies $1-e_z\le (1-L)e_z/L$. At C use the identity $q_3(C)=U(1-c)$. Hence for $L=\min(a,e)$ and $V=(1-L)/L$,
$$
q_3(z)\le U(1-e_z)+(b-U)V e_z,\qquad
q_2(z)+U q_4(z)\le U e_z+(b-U)V q_4(z),
$$
the second by emitting a zero. If $L=a$, emit a one from C and apply this score. Then
$$
m+Uu\le (1-c)U+(b-U)V u,\qquad
m\le (1-c)U(1-U)(1+V)\le 1/(4a).
$$
This contradicts $M_0\le a m$. Assume henceforth $L=e$.

**The return to A.** Let $p=T_{01}(A,A)$ and $S=P_A(01)=a-W$. Since $t\le pW+(S-p)b$, we have $p<b$ or else $t\le p(1-p)\le1/4$, contradicting $t>1/4$. Expanding twice,
$$
M_0=p^2W+\sum_{z\ne A} T_{01}(A,z)(q_2(z)+p q_4(z)).
$$
Some destination must satisfy $(1-p)(q_2+p q_4)>1/4$, since $S\le1-W$ and $p^2(1-p)\le4/27$. C cannot do this since its score times $1-p$ is at most $c(1-p)(u+p)\le c(1+u)^2/4<1/4$, using $c<3/4-u$ and $(3/4-u)(1+u)^2<1$ on $1/4\le u\le3/4$. Thus the largest score away from A is at B. Write $y=q_2(B)\le b(e-b)$ from $q_2\le bP(01)$. We have
$$
1/4<(1-p)(y+pb)\le (y+b)^2/(4b),\qquad
y>\sqrt b-b.
$$
Hence $e>b+1/\sqrt b-1$ and $b>(3-\sqrt5)/2>3/8$ since $e\le1$. In particular $b<1$, $1-e<(1-b)/2$. The score bound at B above gives
$$
y\le U(1-b)+(1-e)((b-U)b/e-U)\le(1-b)\max(U,b/2).
$$
Since $b/2\le\sqrt b/(1+\sqrt b)$, this implies $U>\sqrt b/(1+\sqrt b)$.

**Cost of the other output at A.** The expansion also gives
$$
1/4<p^2 W+(1-W-p)b(1-b+p).
$$
The right side decreases with $W$ since its derivative is $p(p-b)-b(1-b)<0$ for $p<b<1$. At $W=1-b$ it equals $b^2(1-b)+(2b-1)p(b-p)$, bounded by $4/27$ if $b\le1/2$ and by $b^2(3-2b)/4\le1/4$ otherwise. Thus $W<1-b$. Also $W<1/4$. Indeed at $W=1/4$ with $p\le3/4$, four times the right side is at most $p^2+(3/4-p)(1+p)^2=3/4+p/2-p^2/4-p^3\le1$. For $p>3/4$ use $W\le1-p$.

We conclude
$$
W < 2b-b^2/U \le U.
$$
For clarity, the middle term exceeds $2b-b^2-b^{3/2}$. This concave function exceeds $1/4$ on $[3/8,3/4]$ by its endpoint values. On $[3/4,1]$ it is at least $1-b$ by the same argument applied to the difference.

**Tilt the score.** Set $\delta=V(b-U)W/(U-W)$. At every state,
$$
q_2+U q_4\le U+\delta(U-q_4).
$$
At A this follows directly from the original score. At C use $q_4\le c<U$ and $q_2+U q_4\le2Uc<U$. At B it is enough that
$$
(b-U)^2W\le (U-W)(eU-(b-U)b).
$$
Indeed substitute the displayed bound for $y$ before taking the maximum. This inequality follows by replacing $e$ on the right with $b$, when it reduces to $W\le2b-b^2/U$. Emitting one at C and using $u=(1-c)U$ cancels the tilt. Thus $m\le(1-c)U(1-U)\le1/4$, impossible.

## 0110111

The first five owners are ACCAB. Use $u=M_3$, $b=M_4$, and let $e_z$ denote the **one** chance. At C put $p=T_1(C,C)$. Expanding twice,
$$
M_1=p^2q_3(C)+\sum_{z\ne C}T_1(C,z)(q_2(z)+p q_3(z)).
$$
Since $q_3(C)\le1-e_C$, a destination other than C must have $(1-p)(q_2+p q_3)>1/4$ by the same affine bound as above. At B, $q_2(B)\le b(P_B(1)-P_B(11))\le b(e_B-b)$ and $q_3(B)\le b(1-e_B)$, so the score is at most $b(1-b)\le1/4$. At A, $q_2(A)\le u e_A$ and $q_3(A)=u$. The two suffixes 0 and 3 start with 0 but are incompatible, so $e_A<3/4-u$. Consequently
$$
(1-p)u(e_A+p)\le u(7/4-u)^2/4\le (7/4)^3/27<1/4,
$$
also impossible.
