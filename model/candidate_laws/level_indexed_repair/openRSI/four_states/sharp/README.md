# The sharp four-state bound

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial solution.** An autonomous classical device answers the same request repeatedly. It uses a fixed stochastic rule to emit a bit and choose its next internal state, with arbitrary correlation between the two. For any prescribed binary word w that needs more than four states for certainty,

$$
P_4(w)\le x=(4/5)^5=1024/3125 .
$$

The single tick at use five attains x. In particular this proves the comparison at the same deterministic complexity for four states when $D(w)=5$. For larger D the one-tick word of length D could have smaller probability. The general comparison at those lengths remains open.

We use [Qian's clock argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752), the [three-state result of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178) and the earlier [four-state reduction](../README.md#the-finite-list). Only the shortest words and the first incompatibility test are carried over from the last proof. Its exclusions at $4/11$ would not suffice here.

## Seven words

Use the [same definitions](../README.md#how-the-proof-works). Write $q_i(s)$ for the probability of emitting the suffix starting at index i from s, $M_i$ for its maximum and $h_i$ for any maximizing state. Start indices at zero. A necessary condition for a counterexample is $x<M_0\le M_1\le\ldots\le1$. Repeated use of the same matrices makes the success on a word at most the success attainable on each of its factors. A shortest offending factor has deterministic complexity five. Up to complement there are 16 possibilities.

Nine are covered by the [long gap theorem](../../first_tick/SHARP.md) or the [three-run theorem](../../first_tick/SWITCH.md#every-binary-record-with-at-most-three-runs). For the rest, the first five suffixes are pairwise incompatible. Since $x<1/3$, mass alone would allow one state to own three indices. Only early mismatches enter the enumeration. The [early mismatch test](../README.md#who-owns-each-suffix) still applies since $x>1/4$. If $i<j$ and the suffixes differ before offset $j-i$, the first of them has probability at most $M_j(1-M_j)\le1/4$ at $h_j$. In particular they require distinct owners. Number states by first appearance as owners. [Enumeration](check.py) gives these possibilities for $h_0$ through $h_4$.

| Word | Owner strings |
|---|---|
| 001011 | 00123, 01213 |
| 010011 | 01223 |
| 010100 | 01012, 01023, 01213 |
| 0011010 | 00112, 00123 |
| 0100101 | 01203, 01223 |
| 0110010 | 01122, 01233 |
| 0110111 | 01102, 01123, 01203 |

[The last two interval calculations](INTERVAL.md) handle 0100101 and 0110111. Here we treat the other five words.

## Removing one state

Consider the suffix starting at 1, keeping outputs through index 5. Remove $z=h_0\ne h_1$. Redirect a transition emitting bit c into z to a mixture of retained states chosen once for c. Require that this mixture dominates $q_i(z)$ for every $2\le i\le5$ with $w_{i-1}=c$. If each mixture has total mass at most one, send any remaining mass of each redirected edge to a retained state with the same output label. Backward induction then gives success at least $M_1$ for the retained word from $h_1$. At index 5 the probability of emitting its bit already bounds $q_5$ from above, even if the original word had a further symbol.

Use owner $h_i$ with weight $q_i(z)/M_i$. For a suffix extending another, the contribution already made for the longer one also counts towards the shorter one. Thus when the maxima are at least C and all the owners remain, the total weight required is at most the probability of the union of the requested suffix events at z divided by C. Indeed start with the longest words and fill only uncovered differences for their prefixes. For each of the following rows the retained owners differ from z by the early mismatch test or the displayed assignments. The retained words have complexity four, so [the three-state bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178) gives $M_1\le81/256<x$. The [sharp gap theorem](../../first_tick/SHARP.md) also covers 10011 and 11001 directly. For 01011 see the [local proof and rational interval check](RETAINED.md).

* **001011 with 01213.** Retain 01011. The prefix 00 has probability at least $x/M_2$ at z and separates it from 2 through 5. The cost is at most $(1-x/M_2)/M_2\le1/(4x)<1$.
* **010011.** Retain 10011. The prefix 01 excludes 2, 4 and 5. The prefix 010 also excludes 3. Since suffix 5 covers 4, the cost is at most $(q_2(z)+q_5(z))/M_2+q_3(z)/M_3$. Charge the first group at denominator $M_2$ and suffix 3 at $M_3$. The mass in the first group is at most $1-x/M_2$ and the total union mass at most $1-x/M_3$. Hence the cost is at most
  $$
  (1-x/M_2)/M_2 + x(1/M_2-1/M_3)/M_3 .
  $$
  With $v=1/M_3$, maximizing over $1/M_2$ gives $(1+xv)^2/(4x)-xv^2$. Since $h_2=h_3$ we have $M_3\le1-x$. The quadratic decreases for $v\ge1/(1-x)$ and is already below one at that endpoint.
* **0110010.** Retain 11001. For incoming ones cover 2 and 3. The first two letters of 0 separate it from both. For incoming zeros cover 4 and 5. The first three letters separate it from both. The costs are at most $1/(4x)$ using denominators $M_2$ and $M_3$ respectively. In particular $h_5$ remains since its suffix begins with 1.


## Initial 001 with a shared owner of 0 and 1

This case occurs for 001011 and 0011010. Let $A=h_0=h_1$, $b=M_2$, $c=M_3$. The initial blocks 00 and 01 imply
$$
x/b+x/c<1,\qquad b+c>4x>1.
$$
This excludes the owner pattern 00112 since it forces $b+c\le1$. In the remaining 00123 case put $B=h_2$. All other states own a suffix among 3 and 4. At $B$ we have $q_1\le b(1-b/c)$ by opposite labels. Write $a=P_A(0)$ and $p=T_0(A,A)$. Using $q_2(A)\le c(1-a)$, expand
$$
M_0=p^2q_2(A)+\sum_{z\ne A}T_0(A,z)(q_1(z)+p q_2(z)).
$$
At $B$ the score is bounded by $b(1+p)-b^2/c\le c(1+p)^2/4$. At each of the other two states, a disjoint owned suffix costs at least c, so the score is at most $1-c$. Since $p^2\le(1+p)^2/4$, this yields
$$
M_0\le(1-p)\max(c(1+p)^2/4,1-c)\le\max(8/27,1-c).
$$
Hence $c<1-x$ is necessary. But then $b>xc/(c-x)>.63$, $M_1\le c(1-x/b)\le c-x<.345$ and $q_2(A)\le c(1-a)\le c-2x<.017$. Score $q_1+q_2/2$ after a zero at $A$. The required mean exceeds $3x/2$. At $A$ the score is below $.354$, at $B$ it is at most $b(1-b/c)+b/2<.39$ using $.63<b\le c<.673$, and elsewhere at most $1-c<.345$ since $c>2x$. This contradicts the mean.

## 010100

Let $A=h_0,C=h_1,B=h_4,t=M_2,u=M_3,b=M_4$. Denote $P_s(0)$ by $e_s$.

Use the following observation twice. Suppose indices $i,i+2$ have common owner $S$, with suffix pair $WWY,WY$ and $|W|=2$, $Y$ incompatible with the event $W$. Put $p=T_W(S,S)$. Then some $z\ne S$ has
$$
(1-p)(q_{i+2}(z)+p q_{i+4}(z))>x.
$$
Indeed expanding twice gives $M_i=p^2 q_{i+4}(S)+\sum_{z\ne S}T_W(S,z)(q_{i+2}(z)+p q_{i+4}(z))$. If the total outgoing $W$ mass is $a$, the first term is at most $p^2(1-a)$. The rest is bounded by $a-p$ times the largest score. Maximizing over $p\le a\le1$ proves the claim since $p^2(1-p)\le4/27$.

For $S=A=h_2$, this implies at some other $z$
$$
x<(1-p)(q_2+p q_4)\le e_z J(u),\qquad
J(u)=\max_{0\le v\le1}v(1-v+vu)
=\begin{cases}1/[4(1-u)]&u\le1/2,\\u&u\ge1/2.\end{cases}
$$
This uses $q_2\le u e_z$ and $q_2+q_4\le e_z$. The state $B$ is excluded since $q_2(B)\le b(1-b)$ by the early mismatch and $(1-p)b(1-b+p)\le b(2-b)^2/4\le8/27$. So is $h_3$, since $e_{h_3}\le1-u$ and $(1-u)J(u)\le1/4$.

### Owners 01023

The state forced above is $C$, so $e_C J(u)>x$. Since $J(u)\le1/2$ for $u\le1/2$ and $e_C\le1-x/t<1-x/(1-x)<.513$, necessarily $u>1/2$. Now $b\ge u>x/(1-x/t)$ and $t>x/(1-x)$. In particular $u>x/t$ by $t^2-t+x>0$.

Set $c=b(1-b)$ and $R=(t-c)t/x$. Away from $A$ we have
$$
q_2\le c+R(1-q_2-q_4).
$$
At $B$ use $q_2\le c$. At $C,h_3$ the disjoint charge is at least $x/t$ since $1-e_C\ge x/t$ and $1-e_{h_3}\ge u$. From $A$ emit 01 and let $p$ be its self-return mass. At $A$, $q_2=t$, $q_4\le1-x-t$. Therefore $t\le p(1-x-t)+(1-p)b$ and
$$
x<M_0\le c+R(1-x-t)+p(t-c-Rx)
\le c+R(1-x-t)+\frac{b-t}{b-1+x+t}(t-c-Rx)<x.
$$
To see the middle bound, sum the inequality away from A against transitions emitting 01. The weighted sum of the missing masses $1-q_2-q_4$ is at most $1-M_0-t$ before removing A, and A accounts for at least $px$ of it. Also $t-c-Rx=(t-c)(1-t)$ is nonnegative. For the last comparison use the second [coefficient test](#checking-the-two-polynomial-inequalities). Write $t$ as a convex interpolation of $x/(1-x)$ and $1-x$ with weights proportional to $1,v$, then $b$ between $xt/(t-x)$ and 1 similarly.

### Owners 01012 and 01213

Here $C=h_3$, so $m=M_1$ satisfies $m+u\le1$. Write $Z$ for the remaining state other than $A,B,C$. In 01012 the preceding observation at $A$ gives $e_Z>x/J(u)$. In 01213 instead $q_2(Z)=t$ so $e_Z\ge t/u>x/J(u)$.

Apply the observation at $C$ with $W=10$. The score at a state with probability $e$ of emitting zero is at most
$$
(1-p)(q_3+p q_5)\le(1-p)(b(1-e)+p e).
$$
At $B$, $e\ge b$ gives at most $8/27$ for $p\le b$, at most $1/4$ otherwise. At any state its upper bound is also $(1-p)(1-(1-p)e)\le1/(4e)$. Hence $e_A$ or $e_Z$ must be below $h=1/(4x)$.

First suppose $e_Z<h$. Since $e_Z>x/J(u)$, $u>1-1/(16x^2)>.417$. Choose $R\in[.35,.60]$ with
$$
R>(u-x)/(2u+x/b-1),\qquad R(b-u)\le x-b(1-b).
$$
The denominator is positive and the lower endpoint of this open constraint is below $.60$ by $u>.417$. The second constraint permits $.35$ since $(1+.35)^2/4<x+.35u$. The two are compatible by
$$
(x-b(1-b))((2u-1)b+x)>(u-x)(b-u)b,
$$
the first [coefficient test](#checking-the-two-polynomial-inequalities), interpolating $u$ from $.417$ to 1 and $b$ from $u$ to 1.

From $C$ emit 1 and score $q_2+R q_4$. Its expectation is $m+R u>x+R u$. At $B$ the score is at most $b(1-b+R)\le x+R u$. At $A$ the prefix 0101 of 0 costs $x/b$ away from 2 and 4, so the score is at most $u+R(1-x/b-u)<x+R u$. At $C$ the score is at most $1-m-u$.

At $Z$ we have $q_2+R q_4\le h\max_s(q_3(s)+R e_s)$ by emitting 0 first. At $C$ the inner expression is at most $u+R(1-x-u)$. At $B$ it is at most $\max(R,(1+R)^2/4)$ since $e_B\ge b$. At $A,Z$ it is at most $1-(1-R)L$, where $L=\min(2x,x/u)$ by $e_A\ge x/m\ge2x$ and $e_Z>x/J(u)$. After multiplying by $h$ all bounds are below $x+R u$:

* For the first bound this is bilinear in $(R,u)$, checked at endpoints $.35,.60$ and $.417,1-x$.
* For the second use convexity in $R$ and test the two endpoints at $u=.417$.
* For $L=2x$ check the affine inequality in $R$ at the same endpoints. Otherwise $u\ge1/2$ and $x+R u+(1-R)/(4u)\ge x+\sqrt{R(1-R)}>h$.


It remains that $e_Z\ge h$ and $e_A<h$. Then $m>x/h=4x^2>3/7$ and $e_A\ge x/m\ge2x$. Emit 1 from C and score $q_2+q_4/3$. Its unconditional expectation $m+u/3$ exceeds $4/7$. Each destination score is at most $\max_s(q_3(s)+e_s/3)$ by emitting 0 there. At C the inner score is at most $1-m<4/7$ by disjointness of suffixes 1 and 3 and the zero event. At B it is at most $4/9$ by the previous bound with $R=1/3$. At A and Z it is at most $1-4x/3<4/7$ since both zero probabilities are at least $2x$. This contradiction completes the word.

## Checking the two polynomial inequalities

Run `python3 -IBS check.py` and `python3 -IBS interval.py` in this directory. The first program also checks the rational comparisons used in the case split. Here is the coefficient procedure for 010100.

1. For the choice of R clear the positive denominator b. The polynomial is
   $$
   (x-b(1-b))((2u-1)b+x)-(u-x)(b-u)b .
   $$
   Use $u=(.417+s)/(1+s)$ and $b=(u+v)/(1+v)$.
2. For owners 01023 subtract the last upper bound from x and multiply by $x(b-1+x+t)>0$. The polynomial is
   $$
   (x-c)x(b-1+x+t)-(t-c)[t(1-x-t)(b-1+x+t)+x(b-t)(1-t)].
   $$
   Use $t=(x/(1-x)+(1-x)s)/(1+s)$ and $b=(xt/(t-x)+v)/(1+v)$.

Both substitutions use $s,v\ge0$, with the upper endpoints obtained as limits. The program calls the first indeterminate u. It computes the displayed probabilities as numerators over a common positive denominator and multiplies the polynomials by its fourth and fifth powers respectively. The resulting integer polynomials have bidegrees $(4,4)$ and $(10,5)$. All 25 and 66 coefficients respectively are nonnegative, with all four corner coefficients positive. The common denominators have bidegrees $(1,1)$ and $(2,1)$ with positive corners, so dividing back preserves strict positivity also at infinity. This proves both tests, including endpoints.

Together with the [interval exclusions](INTERVAL.md) this rules out $M_0>x$ on every shortest factor. For equality at complexity five, take four successive states. At each use advance with probability $4/5$ and otherwise wait. Emit 1 only on advancing from the last state. Exactly one wait before the tick gives the word 00001 with probability $4(1/5)(4/5)^4=x$.

## What changes for observer P?

**2a · OW-03 calibration.** Keep the [two placements and three preparations](../RECORDS.md#what-p-measures) on bounded Level 202. At P each receipt from H marks an intake. Did S pay during that intake? Seven answers at contacts 25 through 31 identify the phase of the eight-bit pattern. For the next 57 answers the earlier four-state ceiling was $1/1296$ at arbitrary phase. It now falls to **$x^4/16<0.000721$** across phases and to **$x^7<0.000406$** on both measured phases. A four-state cycle still gives certainty for F, the comparison branch.

Start the 57-bit continuation at rotation j of 10010100, numbered from zero. Use the [same disjoint factors](../records.py) as before. Two of the factors, 010100100 and 0100100101, have five suffixes with pairwise early mismatches and therefore cost at most $1/4$ each with four states. The other factors have complexity above four and cost at most x each by the new theorem.

* At $j=0,\ldots,4$ take both mismatch factors and four other factors as in the earlier test.
* At $j=5,6$ use seven copies of 00100101 after skipping $6-j$ letters.
* At $j=7$ take 0100101 and six copies of 00100101.

The measured placements give $j=7,6$ respectively. For each matched prefix the next factor starts in some distribution on the same four states. This justifies multiplication without a reset or independence assumption. The bound is conditional on the fixed phase and a repeated request to an autonomous predictor. It does not apply to a controller reading new inputs at each step or establish a free physical frequency.

Run [records.py](records.py) here to repeat the original payment measurements and verify the stronger products.
