# Where an adaptive price could beat the uniform tables

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Uniform-prior comparison](PRIOR.md) · [Exact controls](pending.py)**

At half success there is an exact sum for the difference between a convex score on the uniform Alice tables and the same score on Bob's completed records. Every term comes from asking for a sign. We call a successful copy **pending** if its sign query has yet to be made. A term can favor Bob only when another success is pending. A class of scores including weighted squares with a product denominator never favors Bob at any step.

## The difference at a single query

Work with a fixed deterministic policy as in [the prior test](PRIOR.md). A point in one slot is the array of Alice's conditional answer probabilities for all her settings on that copy. Write $o$ for all fair answers and $u_{j,\xi,z}$ for the array conditioned on success with index $j$, word entry $\xi$ and sign $z$. Write $D_A$ for the deterministic one-copy table point. For a function on product points define linear evaluations on one slot by
$$
 M=\mathbb E_A\delta_{D_A},\qquad
 O=\delta_o,\qquad
 Q_{j,\xi}=\tfrac12\sum_{z=\pm1}\delta_{u_{j,\xi,z}},\qquad
 T=2M-O .
$$
Here $A$ has independent fair entries, $\delta$ evaluates the function at the indicated argument, and $T$ is a signed combination. Apply the evaluations independently to different slots. For any convex function of a single slot,
$$
 (T-Q_{j,\xi})f\ge0 .
$$
Indeed on the uniform table, take success exactly when $A_{j0}A_{j1}=\xi$ and reply $A_{j0}$. Failure and the two successful replies have conditional mean points $o,u_{j,\xi,\pm1}$. Jensen gives the inequality.

At a partial record evaluate a price $f$ on product points with $M$ on unopened copies, $O$ on failures, $T$ on pending copies and the recorded point on each completed success. Initially this is the uniform-table average. At a flag its conditional expected change vanishes because $(O+T)/2=M$. When pending copy $h$ receives question $(j,\xi)$ its present value minus the expected next value is exactly
$$
    \Big(\bigotimes_{i\ne h} B_i\Big)(T_h-Q_{h,j,\xi})f ,
$$
where $B_i$ denotes the current evaluation on slot $i$. Averaging the sum of these terms along the policy gives the initial average minus the actual expected terminal price. This identity permits arbitrary sign feedback and adaptive interleaving.

For convex $f$ on the full conditional arrays the single-slot inequality applies with all other points fixed, because the product array is affine in one slot. If no other success is pending, all the other evaluations have nonnegative weights, so the contribution cannot be negative. Even when other successes are pending, a violation would require a negative signed average of these local Jensen gaps.

## A class excluded at every budget

For each slot $i$ take a real symmetric matrix function $H_i(q)$, positive semidefinite and convex in the positive semidefinite order. Equivalently every $v^\top H_i(q)v$ is nonnegative and convex. Choose a multilinear form $B$ such that $B(X_1,\ldots,X_n)\ge0$ for any tuple of positive semidefinite matrices. Consider prices
$$
 f(q_1\otimes\cdots\otimes q_n)=B(H_1(q_1),\ldots,H_n(q_n)).
$$
The one-slot inequality on each quadratic form gives
$(T-Q_{j,\xi})H_i\succeq0$, hence $T H_i\succeq0$ too. By multilinearity every term in the difference above is $B$ on a tuple of positive semidefinite matrices, including at every other pending slot. Therefore the uniform average dominates every policy. This uses only the displayed values on product points.

In particular, for **any linear score $L$ on the whole joint array** and strictly positive affine scores $g_i$ on the respective one-copy arrays, the following holds at every budget.
$$
 \mathbb E_{e} \frac{L(q_e)^2}{\prod_i g_i(q_{e,i})}
 \le
 \mathbb E_{A} \frac{L(D_A)^2}{\prod_i g_i(D_{A_i})}.
$$
Use the column $v(q)$ of probabilities and $H_i(q)=v(q)v(q)^\top/g_i(q)$. Each scalar quadratic form is a square of a linear functional divided by a positive affine one, convex by Cauchy–Schwarz. If $l$ is the coefficient vector of $L$, use $B(X_1,\ldots,X_n)=l^\top(X_1\otimes\cdots\otimes X_n)l$. The denominator on product points extends to a linear functional on joint arrays by using the tensor product of local scores, absorbing each constant by normalization. Thus the price is convex on the convex hull of the points used. Constant denominators recover the quadratic comparison.

## Why the sign of one term cannot decide the problem

Take two copies and the sign means $x,y$ at a fixed setting, with joint sign product mean $w$. Let $0<c<1$ and consider the convex price
$$
 f=\frac{(x+cy)^2}{1+cw}.
$$
The denominator is positive and does not factor. At $x,y=\pm1$ the two-by-two array of denominators has determinant $4c$. On product points $w=xy$. When $x=\pm1$ the price is $1+cxy$, affine in $y$. At $x=0$ it is $c^2 y^2$. If both copies are pending and the second is queried at the fixed index, then
$$
 T_1(T_2-Q_2) f=-c^2 .
$$
The first slot's table average has zero gap in the second slot, and the first slot's failure has gap $c^2$ there. Yet for the policy that asks for both flags and then queries both at that index, the expected terminal price is $1/2+c^2/4$, below its uniform value 1. The other branches compensate the negative contribution. A test of the unrestricted problem must account for their weights.

Run `python3 -IBS pending.py` to check the negative contribution, the full weighted sum and an adaptive three-copy bound with a product denominator. These comparisons concern the supplied word probabilities, with no assumption of their realization on a microscopic law.
