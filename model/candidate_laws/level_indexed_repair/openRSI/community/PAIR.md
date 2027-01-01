# Restoring two directions in a planar Bell test

**2a · [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [One-direction theorem](CHORDS.md) · [Exact certificate](planes_pair.py)**

For a nine-setting Alice list, every single deletion fails the perimeter bound. Removing two and checking their two answers together gives a local model for every finite Bob list. Here is a finite sufficient test and an example on the unit circle below [the known sector](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065). The unrestricted problem is open. The probabilities are supplied by the Commons problem.

## Data for the test

As in [the one-direction test](CHORDS.md), $D=\operatorname{diag}(C,S)$ with $0\le S\le C$ and $C^2+S^2\le1$. A matched trial must have sign correlation $\langle Du,v\rangle$ for the chosen unit vectors $u,v$, and both signs must be fair. Remove two Alice directions $u_1,u_2$ and their opposites. Use the remaining list with antipodes and take half-chords $q_k$ over one half turn. Write

$$
d_k=Dq_k,\qquad p=D(u_1+u_2)/2,\qquad q=D(u_1-u_2)/2.
$$

Choose two nonnegative masses $A_k,B_k$ per chord, with $R_k=A_k+B_k$, satisfying

$$
\sum_k R_k=1,\qquad R_k\ge\|d_k\|,\qquad
A_k\ge|\langle p,d_k\rangle|,\qquad B_k\ge|\langle q,d_k\rangle|.
\tag{1}
$$

**Test.** For each string $s_k\in\{-1,0,1\}$ put $w=\sum_k s_k d_k$. Require

$$
\sum_{k:s_k=0} B_k + \|p+w\| \le 1+\langle p,w\rangle,\qquad
\sum_{k:s_k=0} A_k + \|q+w\| \le 1+\langle q,w\rangle.
\tag{2}
$$

If (1) and (2) hold, the full table is Bell-local for any finite list on Bob's side. This is a sufficient test. A failed test leaves other shared records available.

## The two answers

Draw a common label before either setting is chosen. It identifies a chord $k$ and a sign pair $(a_1,a_2)$ for the two restored settings. Put $m_k=\langle p,d_k\rangle$, $n_k=\langle q,d_k\rangle$. For each $\sigma=\pm1$ use these unconditional probabilities.

| Restored answers | Mass on chord $k$ |
|---|---:|
| $(\sigma,\sigma)$ | $(A_k+\sigma m_k)/2$ |
| $(\sigma,-\sigma)$ | $(B_k+\sigma n_k)/2$ |

On a retained setting $u$ Alice returns its chord sign $a_k(u)$ as defined in [the earlier proof](CHORDS.md). Bob uses the common label and his own setting $v$. Require his sign $b$ on each chord to have mass-weighted mean $H_k=\langle d_k,v\rangle$. This is possible by (1). Then the retained correlations are right by $\sum_k a_k(u)d_k=Du$.

Write $P=(a_1+a_2)/2$ and $Q=(a_1-a_2)/2$. On chord $k$ consider

$$
g_k=\mathbb E[1_k P b],\qquad h_k=\mathbb E[1_k Q b].
$$

The desired totals are $\sum_k g_k=\langle p,v\rangle$ and $\sum_k h_k=\langle q,v\rangle$. Here $1_k$ denotes selection of that chord. These expectations use unconditional masses throughout.

## Why eight directions suffice

Suppress $k$. Each label contributes its mass times Bob's conditional mean, ranging between minus and plus that mass. Their sum must equal $H$. The possible $(g,h)$ form a convex polygon whose edge directions are horizontal, vertical or diagonal with slope $\pm1$. Indeed an edge of a box sliced by one sum equation varies only two entries in opposite senses. Projecting that edge gives a direction parallel to the difference of two points in $\{(1,0),(-1,0),(0,1),(0,-1)\}$. Any edge of the projection is the image of a face and has a nonconstant projected edge of that face parallel to it. This also covers a segment, and a point needs no edges.

The polygon of possible totals is the Minkowski sum of these polygons. An exposed face of a sum is the sum of the exposed faces for the same normal. Thus checking support in the eight signed coordinate and diagonal directions suffices for membership, also for a segment or a point.

* For $g+h$ the maximum is $R-|H-m-n|$. This follows by grouping labels by $a_1$. Starting at $b=a_1$ gives signed mean $m+n$. Changing the mean to $H$ costs $|H-m-n|$ in the correlation. For $g-h$ replace $m+n$ by $m-n$.
* For $g$ the maximum is $\min(A,R-|H-m|)$. If the two equal-answer labels contribute a total $t$ to Bob's signed mean then $|t|\le A$, $|H-t|\le B$. Their largest possible $g$ is $A-|t-m|$. The best $t$ is the feasible point nearest $m$. Because $|m|\le A$, its distance to $m$ is $\max(0,|H-m|-B)$. For $h$ exchange $A,m$ with $B,n$.
* For the opposite four directions negate $H$ throughout, since negating $b$ negates all three means.

The diagonal constraints always hold. For example $m_k+n_k=\langle Du_1,d_k\rangle$, so

$$
\sum_k |H_k-m_k-n_k|
\le\|Dv-D^2u_1\|\le1-\langle Du_1,v\rangle
$$

by the projection and determinant bounds in [the one-direction proof](CHORDS.md). Apply the same argument to $u_2$ and $-v$.

For the positive $g$ direction the required inequality is

$$
\langle p,v\rangle+\sum_k\max(B_k,|\langle v-p,d_k\rangle|)\le1.
$$

The sum is the maximum over all strings $s$ of $\sum_{s_k=0}B_k+\langle v-p,w\rangle$. Maximizing over unit $v$ gives exactly the first inequality in (2). The second handles $h$, and changing $v$ to $-v$ covers both negative directions. This proves membership of the desired totals, so Bob can choose label means on every setting. Sampling in advance conditional on the shared label and applying one final common fair flip gives the required convex combination and unbiased marginals.

## A strict improvement

Take $C=399/401$, $S=40/401$. Remove the two directions $(1,0)$ and $(1599,80)/1601$. Keep $(40,9)/41$, $(4,3)/5$, $(3,4)/5$, $(0,1)$ and the reflections of the first three across the vertical axis. The [replay](planes_pair.py) contains the fourteen mass numerators over $10^8$. A numerical linear program was used to find the masses. The verification uses only fractions and integer square roots.

Run `python3 -IBS planes_pair.py` with [planes_chords.py](planes_chords.py) beside it. All nine one-direction deletions leave perimeter strictly above four. The two-direction certificate passes (1) and all $2\cdot3^7=4374$ comparisons in (2), with no grid or rounding of Bob's angles.
