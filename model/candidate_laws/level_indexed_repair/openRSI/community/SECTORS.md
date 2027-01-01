# An entire cap of settings can be restored

**2a · Partial result for [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact example](planes_sectors.py)**

Alice can use a finite list with arbitrarily many directions very near the strong axis together with arbitrarily many far from it. The angular gap specified below between the two sets is sufficient for a single local model against every finite Bob list. This allows tight clusters at the axis which the earlier [one-direction](CHORDS.md) and [two-direction](PAIR.md) tests can miss. The input probabilities are those of the Commons problem. The calculation makes no claim that the repair law produces them.

## Theorem

Use $D=\operatorname{diag}(C,S)$ with $C\ge S>0$ and $C^2+S^2=1$. Alice and Bob choose unit vectors $u,v$ on a matched trial and record signs with prescribed law

$$
P(a,b\mid u,v)=\tfrac14(1+ab\langle Du,v\rangle).
$$

Measure angles from the strong axis, modulo antipodes, in radians. Take $0<H<1$ with

$$
S\sqrt{\log(2/H)}\le 3H/20,\qquad
\delta=\arcsin H,\qquad \eta=SH^2/100.
$$

**If each Alice direction has distance at most $\eta$ or at least $\delta$ from the axis, the table is Bell-local.** Bob's angles are unrestricted. The two parties can be exchanged. For smaller radii apply the theorem after radial normalization and dilute with independent fair signs. Zero weak coefficient is already a product of two bounded functions.

Thus for every admissible $H$, a counterexample requires a direction **strictly between** $\eta$ and $\delta$ on each side. The [listed sector](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065) covers all directions for $S/C\ge0.173$. This theorem reaches the circle at arbitrarily small positive ratios. The unrestricted cases with intermediate angles remain open.

## The two chord lists

Put the far directions in one list and the near directions in another. Include both endpoints of each angular range, the strong axis in the near list and the weak axis in the far list. Add antipodes, remove duplicates and order each polygon by angle. Adding settings is harmless because one can forget their signs.

Take successive half-chords (end minus start divided by two) over a half turn in each polygon. On the far side take the arc from $\delta$ to $\pi-\delta$, then the closing half-chord $f_0=(0,-H)$. Call all its half-chords $f_k$. On the near side take the arc from $-\eta$ to $\eta$, then $g_0=(-\cos\eta,0)$. Call its half-chords $g_l$. Set $d_k=Df_k,\ e_l=Dg_l$.

As in [the chord proof](CHORDS.md), assign a chord sign $a_k(u)$ equal to $+1$ on the counterclockwise half from $-u$ to $u$ and $-1$ on its complement. Telescoping gives $\sum_k a_k(u)f_k=u$ for a far direction, and similarly in the near polygon. For any vector $w$, $\sum_k|\langle w,f_k\rangle|$ is the maximum absolute projection of a far vertex on $w$. This follows by summing the variations of projection on the convex polygon. It holds for $g_l$ as well.

## The joint sign test

Choose masses $R_{kl}\ge|M_{kl}|$ totaling one, with $M_{kl}=\langle d_k,e_l\rangle$. Before either choice, draw $(k,l,\sigma)$ with probability $(R_{kl}+\sigma M_{kl})/2$ for $\sigma=\pm1$. Alice uses chord $k$ for the far list and $\sigma$ times chord $l$ for the near list.

For Bob's choice $v$ we want label contributions $b_{kl\sigma}$ (mass times Bob's conditional sign mean) with

$$
|b_{kl\sigma}|\le (R_{kl}+\sigma M_{kl})/2,\qquad
\sum_{l,\sigma} b_{kl\sigma}=\langle d_k,v\rangle,\qquad
\sum_{k,\sigma}\sigma b_{kl\sigma}=\langle e_l,v\rangle.
$$

These give exactly the desired correlations. Put

$$
u=\sum_k s_k f_k,\qquad z=\sum_l t_l g_l,\qquad
x=Du,\quad y=Dz,\quad I=\{k:s_k=0\},\quad J=\{l:t_l=0\}.
$$

For all unit $v$ the displayed contribution equations are feasible exactly when, for every pair of strings $s,t$ with entries in $\{-1,0,1\}$,

$$
R(I,J):=\sum_{k\in I,l\in J}R_{kl}
\le L(x,y):=1+\langle x,y\rangle-\|x+y\|. \tag{1}
$$

Indeed, by separation from the linear image of the box, feasibility at fixed $v$ is equivalent to testing the right sides against all real coefficients $s,t$. The resulting upper bound on $\langle x+y,v\rangle$ is $\sum_{kl\sigma}(R_{kl}+\sigma M_{kl})|s_k+\sigma t_l|/2$. It suffices to check ternary strings. Replace each coefficient $a$ by $\operatorname{sgn}(a)1_{\{|a|>r\}}$ with the same $r\ge0$ everywhere and integrate in $r$. This recovers both the coefficients and each absolute sum, since opposite signs cancel on the overlap of their intervals. For ternary strings the upper bound is $1-R(I,J)+\langle x,y\rangle$. Maximizing the left side over $v$ proves (1).

After solving separately for each $v$, Bob can sample every answer before learning either choice. A final common fair flip restores unbiased signs. No trial is rejected.

## Mass assignment

The hypothesis implies $S\le H/5$ and, when $H\le4/5$, $S\le H/6$ (use $\log 2>9/16$ and $\log(5/2)>81/100$). In particular $C>0.97$ and $\eta\le0.002$.

The far polygon costs at most a quarter of the transformed enclosing perimeter, as in [the one-direction bound](CHORDS.md). Explicitly

$$
\begin{aligned}
P&=\sum_k\|d_k\|\\
&\le S H + C\cos\delta+\frac{S^2}{2C}\log(2/H)
\le 1-H^2/4 .
\end{aligned}
$$

For the first inequality bound each chord by its arc and use $\sqrt{C^2\sin^2 t+S^2\cos^2t}\le C\sin t+S^2/(2C\sin t)$ on $[\delta,\pi/2]$. For the second use $\cos\delta\le1-H^2/2$ and the hypothesis. The short near arc costs

$$
r=\sum_{l\ne0}\|e_l\|\le\eta\sqrt{S^2+\eta^2}\le1.01S\eta.
$$

Choose row totals $r_k\ge(1+H^2/4)\|d_k\|$ summing to one, which is possible by the bound on $P$.

1. For $k,l\ne0$ set $R_{kl}=|M_{kl}|$.
2. For $l\ne0$ fill $R_{0l}$ so the column totals $\|e_l\|$.
3. Fill each $R_{k0}$ to give row total $r_k$.

Step 2 respects $|M_{0l}|$ because $\sum_k |M_{kl}|\le\|De_l\|\le\|e_l\|$ by projection. In step 3 the same argument applies to rows $k\ne0$. For row zero, $M_{00}=0$ and the previous allocation is at most $r<SH=\|d_0\|$. Hence all masses are valid.

## Checking every string

**The near closing chord is inactive.** If $t_0=0$, the active near columns have total $T=\sum_{l\notin J}\|e_l\|\ge\|y\|$ and $T\le r$. Put $U=\sum_{k\notin I}\|d_k\|\ge\|x\|$. The overlap of the active rows and columns is at most $rU/(SH)$. For ordinary rows this follows by $R_{kl}\le\|d_k\|\|e_l\|$ on ordinary columns. For row zero use its contribution at most $r$ and $\|d_0\|=SH$. Thus

$$
1-R(I,J)\ge(1+H^2/4)U+T-rU/(SH)
\ge U+T+rU \ge\|x+y\|-\langle x,y\rangle.
$$

The middle bound uses $r+r/(SH)\le H^2/4$ from $r\le1.01 S^2H^2/100$ and $S\le H/5$.

**The near closing chord is active.** Now $|z_1|\ge2\cos\eta-1>0.999$, since the other near half-chords have total absolute horizontal projection $1-\cos\eta$. Both $u,z$ have norm at most one by projection. Write $\Delta_u=1-\|u\|^2$, $\Delta_z=1-\|z\|^2$ and $Q=I_2-D^2=\operatorname{diag}(S^2,C^2)$. The two-dimensional determinant identity and $\det Q=\det D^2$ give

$$
L(x,y)=\frac{\Delta_u\Delta_z+\Delta_u z^TQz+\Delta_z u^TQu+(u^TQz)^2}
{1+\langle x,y\rangle+\|x+y\|}.
\tag{2}
$$

The denominator is positive since $\|D\|<1$. In particular it is at most $2(1+\langle x,y\rangle)\le4$.

If $\Delta_u\ge0.09H^2$ then (2) gives $L\ge0.09H^2(0.999S)^2/4>r\ge R(I,J)$. This includes $s_0=0$. Indeed, without the far closing chord the maximum projection of $u$ along a direction at distance $\theta$ from the axis is bounded by the polygon support minus $H\sin\theta$. For $\theta\le\delta$ this is at most $\cos(\delta-\theta)-H\sin\theta\le\cos\delta$. For $\theta\ge\delta$ it is at most $1-H^2\le\cos\delta$.

It remains to handle $\Delta_u<0.09H^2$. Here $|u_1|\le\cos\delta$ implies $|u_2|>0.95H$, and neither closing chord is inactive. We need one estimate on the omitted lengths. If omitted far chords span a total angle $\lambda$, projection on any unit direction of the retained sum is at most $\cos(\lambda/2)$. Indeed bound the projected half-chords by half the integral of the absolute projected unit tangent on those arcs. Among subsets of a half turn of length $\pi-\lambda$ this is largest around the maximum of the absolute cosine. Hence

$$
\sum_{k\in I}\|f_k\|\le\lambda/2\le(\pi/2)\sqrt{\Delta_u}
$$

and the same holds for $g,J,z$. Each ordinary near chord has horizontal component at most $\eta$ times its length. Therefore

$$
R(I,J)\le(\eta+S^2)\frac{\pi^2}{4}\sqrt{\Delta_u\Delta_z}.
$$

In the other direction the arithmetic-geometric mean applied to the middle two terms of (2) yields

$$
L(x,y)\ge
\frac{0.95\cdot0.97\cdot0.999}{1+\langle x,y\rangle}
SH\sqrt{\Delta_u\Delta_z}.
$$

For $H\le4/5$, the lower coefficient of $SH\sqrt{\Delta_u\Delta_z}$ is above $0.46$ and the upper coefficient for $R(I,J)$ is at most $(1/6+1/100)\pi^2/4<0.44$. For $H>4/5$, $\langle x,y\rangle\le\cos\delta+S^2<0.64$. The lower coefficient then exceeds $0.56$ while the upper is at most $(1/5+1/100)\pi^2/4<0.52$. This proves (1) in all cases.

## Exact example

Run `python3 -IBS planes_sectors.py`. The replay uses $C=399/401$, $S=40/401$ and $H=4/5$. It checks every ternary comparison for a finite example with rational masses. A separate perimeter control tests a larger list with clusters near the axis and in the far sector. Even after removing any two directions the remaining perimeter is above four. This prevents the earlier one- and two-direction perimeter tests from certifying that Alice list against all Bob directions. A specified finite Bob list can admit less expensive tests.
