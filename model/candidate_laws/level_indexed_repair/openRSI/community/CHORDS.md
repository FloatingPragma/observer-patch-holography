# Removing one direction from the planar Bell test

**2a · Partial theorem for [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact check](planes_chords.py)**

Alice may set aside any one of her directions and its opposite when checking a polygon perimeter. If the remaining polygon passes, a single shared random record reproduces **all** her comparisons with Bob, including those she set aside. Bob may use any finite list of directions. [Two directions](PAIR.md) admit a separate finite test. This improves the near-axis guarantee in [the earlier result](PLANES.md). The unrestricted problem remains open.

## The test

Take $D=\operatorname{diag}(C,S)$, $0\le S\le C$, $C^2+S^2\le1$. Reflections and exchange of axes give the other cases. For each matched trial Alice and Bob choose unit vectors $u,v$ and record signs $a,b$ with proposed joint frequencies

$$
P(a,b\mid u,v)=\frac{1+ab\langle Du,v\rangle}{4}.
$$

The proposed frequencies come from the problem. No observation of the executable law enters.

**Theorem.** Choose one Alice direction $u_0$. Remove all copies of $\pm u_0$ and adjoin the antipodes of the remaining directions. If the polygon joining their images $Du$ in angular order has perimeter at most four, then the entire table is Bell-local. Either side may be Alice. A segment counts twice its length and an empty list costs zero.

The standard sufficient bound on a full ellipse appears in [#14888, Theorem A](https://github.com/OpenRSI-Foundation/physics-commons/issues/14888). Its finite polygon version uses a random chord. The step here is to save the cost of one direction using the imbalance of a chord and its opposite. The [known sector](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065) covers $S/C\ge0.173$. The [four-setting theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14906) requires one list to have at most four entries. Neither restriction is needed here.

## Why the removed direction fits

Let $A=D^2$ and $Q=I-A$. For any unit vectors $u,z$,

$$
(1+\langle Au,z\rangle)^2-\|D(u+z)\|^2
=\langle Qu,z\rangle^2+(1-\operatorname{tr}A)\det[u,z]^2\ge0.
$$

Indeed the difference on the left is $(1-u^TAu)(1-z^TAz)-[(u^TAu)(z^TAz)-(u^TAz)^2]$. Apply the two-dimensional determinant identity to $Q$ and $A$ and use $\det Q-\det A=1-\operatorname{tr}A$. Since $1+\langle Au,z\rangle\ge0$, this bounds $\|D(u+z)\|$.

For any unit $v$ it follows that

$$
\langle Au-Dv,z\rangle
\le \langle Au,z\rangle+\|D(u-z)\|-\langle Du,v\rangle
\le 1-\langle Du,v\rangle .
$$

Maximize over $z$ and repeat with $-v$ to obtain

$$
\|Au\pm Dv\|\le 1\pm\langle Du,v\rangle. \tag{1}
$$

This is what controls Bob's two sign counts when Alice holds $u_0$ fixed.

## One shared record

If only $\pm u_0$ occur, Alice can use the fixed signs and Bob a sign of mean $\langle Du_0,v\rangle$, with a final common fair flip. Otherwise let $q_k$ be **half** the untransformed successive chords over one half turn. For a remaining vertex $u$ give chord $k$ sign $a_k(u)=+1$ on the counterclockwise half from $-u$ to $u$ and $-1$ on its complement. Telescoping the chords gives

$$
\sum_k a_k(u)q_k=u,\qquad \sum_k|\langle w,q_k\rangle|\le\|w\|
$$

for any vector $w$. The second statement follows since projection along $w$ traverses the width of the polygon twice per full turn and each chord here is halved. Equivalently the sum is the maximum $|\langle w,u\rangle|$ over the remaining vertices.

The perimeter condition says $\sum_k\|Dq_k\|\le1$. Assign masses $R_k\ge\|Dq_k\|$ summing to one, and put $M_k=\langle Au_0,q_k\rangle$. Draw a label $(k,\sigma)$ with probability $(R_k+\sigma M_k)/2$ for $\sigma=\pm1$. This is valid since $|M_k|\le\|Dq_k\|$. Alice returns $\sigma a_k(u)$ on retained directions and the constant $+1$ on $u_0$ before the final flip. Reverse it at $-u_0$.

For Bob's setting $v$, put $H_k=\langle Dq_k,v\rangle$. We need the mass-weighted difference of Bob's means on the two labels of pair $k$ to be $H_k$. Their mass-weighted sum $G_k$ can be any point in

$$
-R_k+|M_k+H_k|\ \le G_k\le\ R_k-|M_k-H_k|. \tag{2}
$$

Indeed these are exactly the conditions $|G_k+\sigma H_k|\le R_k+\sigma M_k$ for both signs. Each interval exists since $\max(|M_k|,|H_k|)\le R_k$. The sums of the endpoints enclose $\langle Du_0,v\rangle$ by (1) and

$$
\sum_k |M_k\pm H_k|\le\|Au_0\pm Dv\|.
$$

Choose $G_k$ in the intervals with that total, for instance by the same interpolation fraction in each. On any supported label Bob draws a sign of mean $(G_k+\sigma H_k)/(R_k+\sigma M_k)$. His mean is the required correlation at $u_0$. At a retained $u$ the correlation is $\sum_k a_k(u)H_k=\langle Du,v\rangle$. No trial is discarded and Bob needs no knowledge of Alice's chosen setting.

A common fair flip makes both marginals unbiased without changing any product. For a finite Bob list, sample Bob's signs for all settings in advance conditional on the label. This gives a convex combination of deterministic sign products.

**Finite-list refinement.** If Bob's list is fixed, the same proof only needs $R_k\ge\max(|M_k|,\max_v|H_k|)$. This condition is sharp for the displayed chord model with these imbalances, since the two label masses bound both signed sums. Failure of the condition does not exclude other local models.

## A bound independent of the number of settings

Suppose all remaining angles have distance at least $\delta>0$ from the strong axis modulo $\pi$. The transformed polygon lies in the ellipse cut off by $|x|\le C\cos\delta$. Perimeter increases under convex inclusion by integration of projection widths. For $C>0$, a quarter of the enclosing perimeter satisfies

$$
\begin{aligned}
S\sin\delta+\int_\delta^{\pi/2}
\sqrt{C^2\sin^2 t+S^2\cos^2t}\,dt
&\le S\sin\delta+C\cos\delta\\
&\quad+\frac{S^2}{2C}
\left(\log\cot(\delta/2)-\cos\delta\right).
\end{aligned}
$$

Use $\sqrt{a^2+b^2}\le a+b^2/(2a)$ and integrate $\cos^2t/\sin t$. A right side at most one suffices. On the circle $C=\sqrt{1-S^2}$ take $\delta=K S\sqrt{\log(1/S)}$ with any fixed $K>1$. As $S\downarrow0$ the right side is

$$
1-\frac{K^2-1}{2}S^2\log(1/S)+o(S^2\log(1/S)).
$$

Thus a counterexample approaching the endpoint requires **at least two distinct directions modulo antipodes on each side** in those shrinking caps for every such $K$ and all sufficiently small $S$. One of the directions may be exactly axial. This is a necessary condition only.

## Exact example

For $C=399/401$ and $S=40/401$ take $(\cos\delta,\sin\delta)=(40/41,9/41)$. The right side is below one using $\log 9<11/5$. This covers any number of directions outside the two caps and any one antipodal pair in them, against every finite Bob list. The ratio $S/C=40/399$ lies below $0.173$ and the radius is one.

Run `python3 -IBS planes_chords.py`. The replay uses two lists with eight Alice directions and eleven Bob directions each. The removed direction is the strong axis in one list and $(9999,200)/10001$ in the other. In each case the full polygon has perimeter **above** four and the remaining polygon has perimeter below four, certified by rational enclosures. The replay checks the interval construction and all 704 joint probabilities exactly.
