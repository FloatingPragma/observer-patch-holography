# Why the integer part enters the first-tick bound

Use the notation of the [first-tick proof](README.md). We prove $p_m\le c_r$ for $\lambda<1/5$, where $r=\max(1,\lfloor d/m\rfloor)$. The key point is that at most $\lfloor d/m\rfloor$ disjoint simple cycles of length m fit in d states. A closed walk of length m can revisit states. We bound those contributions separately.

## A positive expansion

Take the simple directed cycles of Q, including loops, counted up to cyclic rotation. The activity of cycle i is $w_i z^{l_i}$, with $l_i$ its length and $w_i$ the product of its edge weights. Call a cycle marked if it visits S. For a family F let $D_F$ be the sum of products of **negative** activities over pairwise vertex-disjoint subfamilies, including the empty product. The determinant expansion gives $D_F=\det(I-zQ)$ for the full family. Keeping only unmarked cycles gives $\det(I-zQ_U)$.

The terms of $-\log D_F$ have a useful description. For each ordered list of n cycles from F, allowing repetition, make a graph on the n labels by joining cycles sharing a vertex. In particular, copies of the same cycle are joined. Multiply the activities, divide by $n!$, and multiply by the number of acyclic orientations of this graph with a unique sink at one **specified** label. Sum over $n\ge1$ and all lists. This counts each list with the prescribed factor, even when some cycles agree.

To verify the formula, expand $D_F^x$ for positive integral x. Each list contributes its product divided by $n!$, times $(-1)^n$ times the chromatic polynomial of its graph at x. Indeed each color selects a disjoint subfamily from one copy, and the labels can be assigned in $n!$ ways to any fixed collection of colored occurrences. Compare coefficients of x as polynomials at each degree in z and negate. For a graph on n labels, $(-1)^{n-1}$ times the linear coefficient of its chromatic polynomial counts the stated orientations. A singleton gives one and a disconnected graph gives zero. In a connected graph take an edge to the specified sink. It must point into that sink. Deleting it either leaves a unique sink or leaves precisely the two endpoints as sinks. The first class corresponds bijectively to the orientations after deletion with the same unique sink. The second corresponds to those after contraction with the merged endpoint as unique sink. In the inverse direction all edges incident to these sinks point inwards, including both copies of any parallel edge. This is deletion and contraction for the signed coefficient. In particular the count is independent of the specified label.

Every contribution is nonnegative. The series at one is finite for the full family by the trace expansion. Every subfamily retains just the lists with all entries in it, so all those series converge at one as well. Exponentiating shows $D_F(1)>0$ for every subfamily, by continuity from zero. Subtracting the expansion restricted to unmarked cycles shows that $\log G$ retains precisely the lists containing at least one marked cycle.

## Marked simple cycles of the target length

Let J consist of the marked cycles of length exactly m and put $a=\sum_{i\in J}w_i$. All lists using only J contribute $-\log D_J(1)$ to $\log G(1)$. We claim

$$
 D_J(1)\le (1-a/r)^r,\qquad 0\le a<r.
$$

If two positive cycles in J intersect, their product never appears in the disjoint-family polynomial. Move weight from one to the other at fixed sum in a direction that does not decrease $D_J(1)$, which is affine on that segment. Continue until one weight vanishes. All induced subfamily values stay positive. Otherwise, at a first zero all are nonnegative. Adding a cycle to a zero-valued subfamily subtracts its weight times the value on the subfamily disjoint from it. Thus the enlarged value is also zero, forcing $D_J(1)=0$, impossible. Repeat until only disjoint cycles remain. Their number is at most r, each weight is below one, and their sum is a. Apply the arithmetic-geometric mean inequality to the factors one minus weight, padding with ones to r factors. When $m>d$ the initial family is empty.

## The other lists

Among all remaining terms of $\log G$, denote the total weight at degree m by v, and the total at every other degree combined by H. Thus $u=a+v$ and $H\ge\lambda$. Split $v=v_1+v_2$ according as there is one marked occurrence or at least two.

**Two or more.** We have $v_2\le\lambda^2/2$. For each labeled list designate two marked occurrences by a fixed rule. Count orientations with the first as unique sink. Split off the labels that have a directed path to the second, including that label itself. The first belongs to the complement. All edges across the cut point out of the part split off. Each part has a unique sink in its induced orientation, the designated label on that side. The two induced orientations and the split therefore determine the original orientation. This bounds the count by the sum, over unordered splits separating the two labels, of products of the two sink counts. Enlarging to all unordered splits with both sides marked can only increase the bound. After summing over lists of total length m with the factorial divisors, this last sum is

$$
 \frac12\sum_{j=1}^{m-1}L_j L_{m-j}\le\lambda^2/2.
$$

Indeed choosing h out of n labels for an ordered first part changes $1/n!$ into $1/(h!(n-h)!)$ and each unordered split was ordered twice.

**One.** A list counted by $v_1$ has a single marked cycle i with $l_i<m$. Keeping the terms linear in its activity with all other marked activities set to zero gives its entire series

$$
 w_i z^{l_i}\frac{\det(I-zQ_{U\setminus V_i})}{\det(I-zQ_U)},
$$

where $V_i$ is its vertex set. This follows from deleting i in the disjoint-family sum. The logarithm of the determinant ratio again has nonnegative coefficients and zero constant term. If the sum of these coefficients is b, normalizing the ratio at one gives the law of a sum of independent positive jumps with a Poisson count of mean b. For $b=0$ the sum is zero. Otherwise condition on the jump list as in the [main proof](README.md#the-small-jumps-and-the-jump-of-size-m). A given positive excess requires one particular positive count, if any. Its probability is at most $1/e$, the largest Poisson mass at a positive count over all means. Thus degree m accounts for at most $1/e$ of the total weight for this i. All its other degrees contribute to H. Summing gives $v_1\le H/(e-1)$.

## Combining the costs

For $\lambda<1/5$,

$$
 v+\lambda^2\le H/(e-1)+3\lambda^2/2\le H
$$

since $1/(e-1)+3/10<1$. The remaining contribution R to the numerator is at most $\lambda^2/2$ by the jump list. Set $t=v+\lambda^2/2$. Then $H+v\ge2t$ and

$$
 p_m\le D_J(1)e^{-H-v}(a+t)
 \le e^{-2t}(1-a/r)^r(a+t)
 \le c_r e^{-2t}(1+t/r)^{r+1}\le c_r .
$$

The penultimate inequality applies the arithmetic-geometric mean inequality to r copies of $1-a/r$ and one copy of $a+t$, whose sum is $r+t$. The last uses $(r+1)/r\le2$. For $m>d$ we have $a=0$ and already $p_m\le te^{-2t}\le1/(2e)<1/4$.
