# Three states and one tick on use five

**Part of [the comparison at complexity five](README.md).** The maximum probability of 00001 at three states is $1/4$. A three-state device attaining it starts at A. A emits 0 and goes to B. B emits 0 and goes to A or C with equal probability. C emits 1. The successful path takes the first option once and then the second. We prove the upper bound by retaining the exact lengths of excursions in [Qian's argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752).

## Condition on the states of the last departures

Write $Q=T_0$. Use strictly positive transition probabilities first and take limits by continuity of finite-word probabilities. Stop at the first 1. Condition on a [last-departure path](../first_tick/README.md#a-conditional-single-tick-bound) with k distinct states up to and including the state which issues 1. We count each departure on that path, including the last tick. Before each of those departures the process may make excursions back to that state avoiding the earlier states of the path.

Put $D(z)=\det(I-zQ)$. Without its constant weight, the generating function for the excess time over k on this path is

$$
G(z)=\frac{\det(I-zQ_{\rm unused})}{D(z)} .
$$

Here the subscript restricts both indices to the states outside the path, with empty determinant one. Indeed on any remaining set U, the sum of weights for all zero walks from i back to i, including the empty walk, is the diagonal entry of $(I-zQ_U)^{-1}$. The cofactor formula gives the determinant ratio after deleting i. The factors telescope. Thus the conditional probability of interest is $[z^{5-k}]G(z)/G(1)$. These generating functions converge at one because all row sums of Q are strictly below one.

For $k=1$ the [conditional single-tick estimate](../first_tick/README.md#a-conditional-single-tick-bound) already gives $1/4$. For the other cases call the diagonal entries $a,b,c$. Write r, s, w for the products of the opposed off-diagonal entries between the pairs $(b,c),(a,c),(a,b)$ respectively, and l for the sum of the two directed three-cycle products. Then

$$
D(z)=(1-az)(1-bz)(1-cz)
-z^2[(1-az)r+(1-bz)s+(1-cz)w]-z^3 l .
$$

## Two states on the path

Let c be the unused diagonal. Set $L=(1-a)(1-b)$ and $H=(a+b)(a^2+b^2)$. Since $G(z)=(1-cz)/D(z)$,

$$
\begin{aligned}
1/G(1)&=L-[(1-a)r+(1-b)s+l]/(1-c)-w=L(1-t),\\
[z^3]G&=H+(a+2b+c)r+(2a+b+c)s+2(a+b)w+l .
\end{aligned}
$$

The first line defines $0\le t<1$. Each contribution to t is nonnegative. Per unit contribution the second line gains at most the largest of

$$
(1-b)(1-c)(a+2b+c),\quad
(1-a)(1-c)(2a+b+c),\quad
2(a+b)L,\quad (1-c)L.
$$

Interchanging a and b covers the second case with the first. Bound the final term by L. It therefore suffices to show $L(1-t)(H+tU)\le1/4$ for each of the three resulting choices U.

## Three states on the path

Now $G(z)=1/D(z)$. Set $L=(1-a)(1-b)(1-c)$, $H=a^2+b^2+c^2+ab+bc+ca$ and $D(1)=L(1-t)$. Again $0\le t<1$. Here $[z^2]G=H+r+s+w$. The contribution of each two-cycle per unit of t is the product of the corresponding two diagonal deficits. The three-cycle adds nothing to this coefficient. By symmetry it suffices to check the same inequality for $U=(1-b)(1-c)$.

## Exact coefficient verification

[Run the checker](tick.py) with `python3 -IBS tick.py`. It checks $1-4L(1-t)(H+tU)\ge0$ throughout the unit cube in $a,b,c,t$, allowing the four variables to vary independently. For each variable y of degree n, substitute $y=v/(1+v)$ and multiply by $(1+v)^n$. A monomial $y^i$ contributes $v^i(1+v)^{n-i}$. Nonnegative coefficients prove the bound, including the endpoint by continuity. If needed, split a coordinate at its midpoint and use both substitutions $y/2$ and $(1+y)/2$ with the positive multiplier $2^n$ before repeating. The three two-state tests take 1, 1 and 2 terminal boxes respectively, the three-state test 8. These integer calculations give the claimed upper bound conditionally on every path, hence also on averaging.
