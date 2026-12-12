# Why the isolated electrical prices are exactly equal

In the [four-word preparation](drive.py) the red and blue colours both carry charge $+1$. Exchanging their labels does not affect the electrostatic price. This leaves three different charge assignments. **All three have the same isolated longitudinal phase per field comparison** on the regular honeycomb. The cancellation uses the six directions of the triangular lattice and one identity from counting paths. It needs no fitted phase.

[Choice of spectators](DESIGN.md) · [Integer certificate](test_proof.py) · [Kernel conventions](../../release/mesh.py)

## Which prices are compared?

In units of one third of a face pitch use the axial addresses

$$
 a=(2,-1),\quad b=(1,1),\quad c=(2,2),\quad d=(1,4).
$$

A subscript such as $ad$ gives the sites of the two lowers of charge $-3$. The other two sites carry colours. Place a fixed lower at $(-4,5)$ and five green colours at $(-5,4),(-4,-1),(-2,4),(-1,2),(-1,8)$. Include the image of each of those six under $z\mapsto(3,3)-z$. The total charge is zero. Both inner assignments of red and blue occur with lowers at $ad$. The other two words have lowers at $ac$ and $bd$. Inversion interchanges the last two, so $V_{ac}=V_{bd}$.

Write $E_{ij}$ for the triangular potential at displacement $(i,j)$, with $E_{00}=0$. Use the positive Laplacian $L E(r)=6E(r)-\sum_{u\in U}E(r+u)$ where

$$
 U=\{\pm(1,0),\pm(0,1),\pm(1,-1)\}.
$$

At owner $x$ let $i$ denote the common residue of its coordinates modulo three, either 1 or 2. Write $x=3x'+(i,i)$ and similarly $y=3y'+(j,j)$. With $w=x'-y'$ and $h=i-j$, the owner kernel in the script is

$$
 K(x,y)=E(w)+E(w+(h,0))+E(w+(0,h)),\qquad
 V=\frac1{108}\sum_{x,y}q_x K(x,y) q_y .
$$

For the swap at $a,b$ the internal terms of that pair are unchanged. The charges elsewhere give

$$
 108(V_{ad}-V_{bd})=-8F,\qquad
 F=\sum_{y\ne a,b}q_y[K(a,y)-K(b,y)]
   =-2E_{00}+8E_{01}-7E_{02}+E_{22}.
$$

To check the last equality, permute the three entries of $(i,j,-i-j)$ and reverse all signs together. The two smallest absolute entries label each symmetry class. The [test](test_proof.py) gives each class an independent integer basis vector, calls the actual owner kernel and compares all coefficients of the full quadratic prices.

## A finite cancellation

Put $T E(r)=\sum_{u\in U}\det(r,u)E(r+u)$. The entire certificate, before any numerical evaluation, is

$$
 \boxed{-3F=T E(1,2)+L E(1,2)+2 L E(0,2)-L E(1,1)-6 L E(0,1).}
$$

Expand the six neighbours and group by the same symmetry classes. For instance $T E(1,2)=-2E_{22}+E_{13}+3E_{03}+2E_{02}-E_{11}-3E_{12}$. Each Laplacian on the right is away from the origin and vanishes for the regular Green kernel.

To see why $T E$ also vanishes, let $p_k(r)$ be the probability that $k$ independent uniform steps in $U$ end at $r$, starting at the origin. Among all paths of length $k+1$ ending at $r$, the number whose last step is $-u$ is $6^k p_k(r+u)$. Permuting step positions shows that the vector sum of all last steps is the number of paths times $r/(k+1)$. Its determinant with $r$ is zero. Thus $T p_k(r)=0$ **at every finite length**, including unreachable endpoints. Constants also drop out of $T$.

For clarity about the domain, take
$E^{(m)}(r)=\tfrac16\sum_{k=0}^m[p_k(r)-p_k(0)]$.
Then $L E^{(m)}=\delta_0-p_{m+1}$. Even before the limit the certificate gives the exact remainder

$$
 3F^{(m)}=p_{m+1}(1,2)+2p_{m+1}(0,2)-p_{m+1}(1,1)-6p_{m+1}(0,1).
$$

The triangular walk has Fourier multiplier $\phi=(\cos k_1+\cos k_2+\cos(k_1-k_2))/3$, with $|\phi|<1$ almost everywhere. Thus each terminal probability tends to zero. Summing the geometric series gives the same regular $E$ as the mesh limit, the normalized integral of $(\cos(k\cdot r)-1)/[6(1-\phi)]$. The quotient is bounded near zero, so dominated convergence applies and the periodic grid averages converge to that integral. Consequently $F=0$ exactly. On a single finite torus the wrapping paths have different lifted endpoints. The same cancellation need not hold there. The extrapolated numbers in [the replay](readings.json) check the implementation.

## A control that retains a detuning

If both colours are moved to the outside, the lowers are at $bc$. This charge assignment is absent from the prepared four words. Its price satisfies

$$
 V_{bc}-V_{ac}=\frac8{27}(E_{01}-E_{11})\ \ge\ \frac4{405}.
$$

Indeed the same swap sum now gives $F+4(E_{01}-E_{11}-L E(0,1))$. On a periodic grid of side $n$ the triangular potential has $L E_n=-1/n^2$ off the origin. Its maximum among nonzero displacements must occur next to the origin, since any other maximizer would have nonnegative Laplacian. Symmetry gives $E_{01}\ge E_{12}$ in the limit. The origin equation gives $E_{00}-E_{01}=1/6$. The equations at $(0,1)$ and $(1,1)$ give $5(E_{01}-E_{11})=1/6+(E_{01}-E_{12})$, proving the bound.

This result removes isolated electrostatic precession between the prepared alternatives. It does not remove phases between two stations, establish that the preparation is dynamically selected, or identify the response with gravitational acceleration.

Run from RER with

~~~sh
python -B -m pytest -q -p no:cacheprovider -W error model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/clock_pair/shield/test_proof.py
~~~
