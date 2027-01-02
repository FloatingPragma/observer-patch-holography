# Six local sky angles with only a lower bound on the rapidities

**2b · A geometric implication used in the [six pressure comparisons](KICKS.md).** This is a statement about observer velocities under the proposed free launch. It assumes no correspondence between the installed port labels and physical angles.

Suppose $U_0,\ldots,U_5$ are future unit velocities, with $U_6=U_0$, on the hyperboloid of curvature $-1$. Give the edges arbitrary lengths $\ell_i=d(U_i,U_{i+1})\ge L>0$. Use metric signature $(-,+,+,+)$ so that $\cosh d(U,V)=-U\cdot V$. The unit bearing to $V$ in $U$’s frame is $(V-\cosh(d)U)/\sinh(d)$. Its inner products give the triangle cosine laws below. At $U_i$ let $\alpha_i$ be the smaller angle between the directions to its two neighbours. Then
$$
\min_i \sin(\alpha_i/2)\le\frac{\cos(\pi/6)}{\cosh(L/2)}.
$$
Equality holds only on the regular planar hexagon of side $L$, up to isometry and ordering around the hexagon. Neither simplicity nor planarity is assumed.

## Proof

Set $\alpha=2\arcsin(\cos(\pi/6)/\cosh(L/2))$. For a regular hexagon of side $L$ this is its interior angle, by bisecting a central triangle and applying the hyperbolic cosine law for angles. A useful strict bound is
$$
\cos\alpha=\tfrac12(3t^2-1)<t=\tanh(L/2),\qquad 0<t<1.
$$

**Half a circuit.** Consider any chain $A,B,C,D$ of edge lengths $a,b,c\ge L$ with the two interior angles at least $\alpha$. We prove
$$
A\ne D,\qquad \angle BAD+\angle CDA\le\alpha .
$$

In $ABC$ write $\theta=\angle ABC$, $x=\angle BAC$, $z=\angle ACB$ and $r=AC$. The hyperbolic cosine and sine laws give
$$
\cot z=\frac{\sinh b\coth a-\cosh b\cos\theta}{\sin\theta}.
$$
The derivative in $\theta$ has the sign of $1-\tanh b\coth a\cos\theta$, strictly positive since $\cos\theta<\tanh L$. Thus $z$ decreases with $\theta$, and so does $x$ by symmetry. Also
$$
\sinh b\coth a>(1+\cosh b)\cos\alpha
$$
because $\tanh(b/2)>\cos\alpha$. Hence $z<\alpha$, and likewise $x<\alpha$. At $\theta=\pi$ use $x=z=0$.

At C the triangle inequality on its sky gives $\gamma=\angle ACD\ge\alpha-z>0$, in particular $D\ne A$. For a triangle with sides $r,c$ enclosing $\gamma$, the sum $Q$ of its other angles satisfies
$$
\tan(Q/2)=\frac{\sinh r+\sinh c}{\sinh(r+c)}\cot(\gamma/2)
=\frac{\cosh((r-c)/2)}{\cosh((r+c)/2)}\cot(\gamma/2).
$$
Indeed divide the sum of their sines by the sum of their cosines and apply the same triangle laws. This expression decreases with $\gamma$ and, for $\gamma<\pi$, strictly decreases with each length. The collinear case $\gamma=\pi$ contributes zero.

At A another sky triangle inequality therefore gives
$$
\angle BAD+\angle CDA\le x+Q(r,c,\alpha-z).
$$
The right side is largest when $\theta=\alpha$, since $r$ increases and $x,z$ decrease with $\theta$. For fixed lengths this bound is attained by putting A and D on the same side of BC in one hyperbolic plane, with the two internal angles equal to $\alpha$. This gives a convex quadrilateral. Indeed $\angle ACB<\alpha$ and $\angle CBD<\alpha$ by the same estimates on the two end triangles, so the diagonals cross. Both sky triangle inequalities above are equalities.

**Dependence on the lengths.** The maximal sum just computed strictly decreases with $c$ by the formula for $Q$. Reversing the planar chain shows that it also strictly decreases with $a$. Set $a=c=L$ to maximize it.

In the symmetric planar picture the two endpoints have equal distance from the line BC. Here is a direct check that their equal angles decrease as $b$ grows. In hyperboloid coordinates with time first set
$$
B=(1,0,0),\quad C=(\cosh b,\sinh b,0),\quad
A=(\rho\cosh f,\rho\sinh f,k),\quad
D=(\rho\cosh(b-f),\rho\sinh(b-f),k),
$$
where $k=\sinh L\sin\alpha>0$, $\rho=\sqrt{1+k^2}$ and $\tanh f=\tanh L\cos\alpha$. Thus $2f<L\le b$. Boost by $-f$ along BC. Then $A=(\rho,0,k)$, $D=(\rho\cosh u,\rho\sinh u,k)$ with $u=b-2f>0$. In the orthonormal tangent basis $(0,1,0),(-k,0,-\rho)$ at A, the direction to D has coordinates proportional to
$$
(\sinh u,k(\cosh u-1)).
$$
Its angle from the first axis is $\arctan(k\tanh(u/2))$, strictly increasing in $b$. The direction to B is proportional to $(-\sinh f,k\cosh f)$, with fixed angle in $(\arctan k,\pi)$. So $\angle BAD$ strictly decreases, and $\angle CDA$ agrees by symmetry.

The maximum is thus at $a=b=c=L$, the half of a regular hexagon. Its diagonal bisects the two endpoint angles and their sum is $\alpha$.

**Closing the circuit.** Suppose all six angles are at least $\alpha$. Split at opposite vertices $U_0,U_3$. Their diagonal exists by the half-circuit result. At each endpoint the angle between the two polygon edges is at most the sum of their angles to that diagonal. The two half-circuit bounds give $\alpha_0+\alpha_3\le2\alpha$. Thus the claimed inequality follows. Equality throughout forces all edge lengths to be $L$ and the internal angles of the halves to equal $\alpha$. Equality in the sky inequalities at C forces each half into a plane. Equality at $U_0$ places the two halves in that same plane on opposite sides of the diagonal. This is the regular hexagon.
