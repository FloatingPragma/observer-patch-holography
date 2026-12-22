# Counter bounds at every refinement

**1 and 2a · Finite implication.** In the [counter plan](COUNTER_PLAN.md),
every sequence of recorded busy decisions gives bounded changes of the
share, positive frozen quadratic energy and a stable frozen split step.
The coefficient can change by order one over one optical radius.
The last section gives a repeated three-write pattern for which the
homogeneous evolution grows without bound.

## From the readings to a share

Use the [round chart](../unison/round_screen/geometry.py) at any level
with subdivision count \(n=2^L\) and \(20n^2\) faces. Set
\[
 R=n\sqrt{5\sqrt3/(4\pi)},\quad h=1/3,\quad c_0=\sqrt{3/2},
 \quad m=c_0/(2R),\quad
 M=\left\lceil\frac1{2hm}\right\rceil,\quad \delta=\frac1{2M}\le hm .
\]
Each corner starts with \(q_i=0\). On receipt of a rate report let
\(b_i=1\) if its magnitude is at least \(\sqrt6\) and zero otherwise.
The [update](counter.py) uses old neighbours simultaneously,
\[
 q'_i=\min\{M,\max(0,q_i+2b_i-1,\max_{j\sim i}q_j-1)\},
 \qquad d_i=1-\delta q_i .
\]
The new count first affects the next write. Two receivers agreeing
on the chart and preceding reports recover identical counts by induction.
This adds one classical register of \(\lceil\log_2(M+1)\rceil\) bits per
corner. Its size grows with level. The bound concerns this register
alone, without quantizing oscillator memories or reports.

For every edge \(ij\), \(|q_i-q_j|\le2\). Indeed this holds at opening.
If it holds before an update, all candidates for \(q'_i\) are at most
\(q_i+1\), and its own candidate gives \(q'_i\ge q_i-1\).
Also \(q'_j\ge q_i-1\). Exchanging \(i,j\) proves the induction.
Consequently
\[
 1/2\le d_i\le1,\qquad |d'_i-d_i|\le\delta,\qquad
 |d_i-d_j|\le2\delta .
\]
A new decision affects the next count there and thereafter propagates
at most one neighbour per update through this recursion. That statement
only concerns the counter's dependence on input bits.

A run of all-busy reports raises every count to \(M\) in at most \(M\)
updates. Under all-quiet reports the global maximum decreases by one
per update until zero. From opening, sustained uniform busy reports
first give share \(1/2\) on write \(M+1\), with
\(1\le Mhc_0/R<1+hc_0/R\). These are conditional response times.
Whether repair lasts long enough and which decisions occur are separate
questions about the records.

## A uniform chart estimate

Write \(A_i\) for the lumped corner weight and \(w_{ij}\) for the edge
stiffness. Let \(\gamma_i=\sum_{j\sim i}w_{ij}/A_i\) and
\(\Gamma=\max_i\gamma_i\). We show \(\Gamma<12.471\) independently
of \(n\). On a unit parent icosahedron adjacent unit directions have
dot product \(c=1/\sqrt5\). The plane of a parent triangle has distance
\(\rho=\sqrt{(1+2c)/3}\) from the origin. Write \(u\) for a planar
subdivision vertex, so \(\rho\le |u|\le1\). The chart sends it to
\(R\widehat u=Ru/|u|\).

First every projected chord triangle is acute. At \(u\), let \(a,b\)
be the two planar edges of one small triangle, meeting at 60 degrees.
Projecting the two corresponding chord vectors perpendicular to
\(\widehat u\) gives positive multiples of the projections of \(a,b\).
The projected planar vectors have dot product at least
\(|a||b|[1/2-(1-\rho^2)]>0\), since the component of \(\widehat u\)
parallel to the parent plane has squared length at most \(1-\rho^2\).
Both chords also have nonpositive radial component. This works at
each vertex, so the cotangent edge weights are positive.

Before radial projection each small triangle scaled by \(R\) has
altitude \(H=(R/n)(\sqrt3/2)\sqrt{2(1-c)}\). For its vertices \(u,v,w\),
let \(l\) be the line through \(v,w\) in the original unscaled plane.
The projected altitude at \(u\) is at least the distance from
\(R\widehat u\) to the plane spanned by \(v,w\). This distance is
\[
 \frac{H\rho}{|u|\operatorname{dist}(0,l)}\ \ge\ H\rho .
\]
Indeed the sine of the angle between the two planes intersecting in
\(l\) is \(\rho/\operatorname{dist}(0,l)\), and
\(\operatorname{dist}(0,l)\le |v|\le1\).

For an incident chord triangle \(T\) of area \(|T|\) and altitude
\(H_{iT}\), its two cotangents opposite the edges from \(i\) sum to
\(2|T|/H_{iT}^2\). The chart multiplies each cotangent by \(\sqrt3/2\)
and contributes \(2|T|/(3\sqrt3)\) to \(A_i\). Thus
\[
 \gamma_i=\frac92
 \frac{\sum_{T\ni i}|T|H_{iT}^{-2}}{\sum_{T\ni i}|T|}
 \le\frac{9}{2H^2\rho^2}<12.471 .
\]

## Positive energy at a frozen reading

Use the [curvature-corrected coefficient](RESERVE.md). Write
\(x_i=\sqrt{A_i}f_i,\ (Gx)_{ij}=\sqrt{w_{ij}}(f_i-f_j)\),
\(D=\operatorname{diag}(d)\) and \(s_{ij}=(d_i+d_j)/2\).
Then
\[
 K=G^T\operatorname{diag}(s_{ij})G+
 \operatorname{diag}\left(m^2d_i+
            \frac1{4A_i}\sum_j w_{ij}(d_i-d_j)\right).
\]
The diagonal potential need not be positive separately. Combine
its spatial term with the gradient on each undirected edge once.
Writing \(s=s_{ij},\ r=d_i-d_j\), their contribution to \(x^TKx\)
divided by \(w_{ij}\) is
\[
 s(f_i-f_j)^2+\frac r4(f_i^2-f_j^2)
 =s\left(f_i-f_j+\frac r{8s}(f_i+f_j)\right)^2
      -\frac{r^2}{64s}(f_i+f_j)^2
 \ \ge\ -\frac{\delta^2}{4}(f_i^2+f_j^2).
\]
Here \(s\ge1/2,\ |r|\le2\delta\). Summing and adding the pin gives
\[
 K\succeq (m^2/2-\Gamma/(16M^2))I
 \succeq m^2(1/2-h^2\Gamma/4)I
 \succ 0.1535\,m^2 I .
\]
The gradient term is at most \(2\Gamma I\) by the squared difference
inequality. The diagonal correction is bounded above by
\(\Gamma/(4M)\). Since \(D\preceq I,\ m^2<0.545\),
\[
 h^2\lambda_{\max}(D^{1/2}KD^{1/2})
 \le h^2(2\Gamma+m^2+\Gamma/(4M))<3.18<4 .
\]
Thus each frozen, coherent, unforced kick–drift–kick preserves the
positive modified energy
\[
 E_d(x,p)=p^TDp+x^T(K-h^2KDK/4)x .
\]
To check, set \(x=D^{1/2}y,\ p=D^{-1/2}v\) and diagonalize
\(D^{1/2}KD^{1/2}\). Each eigenvalue \(\lambda\) yields the scalar
step preserving \(v^2+\lambda(1-h^2\lambda/4)y^2\). The lower
bound on the pin scales as \(R^{-2}\). This is a finite-chart
statement for the specified coherent strokes.

## Switching can defeat a frozen bound

The counter can both rise and fall, so the monotone total variation
argument for Reserve no longer applies. There is an explicit obstruction
to bounding every coherent product by a single conserved positive
quadratic form.

On the unsubdivided icosahedron, \(M=3\), the edge length is
\(\ell=R\sqrt{2(1-c)}\), \(w=1\), and \(A=5\ell^2/6\).
Functions constant on each antipodal pair with the six pair values
summing to zero have adjacency eigenvalue \(-1\). Each vertex sees
one member of every other pair. Thus \(G^TG+m^2I\) has eigenvalue
\(\lambda=36/(5\ell^2)+m^2\) there. For spatially uniform \(d\) the
curvature correction vanishes and the coherent mode advances by
\[
 P(a)=\begin{pmatrix} C_a&a\\
 -a\lambda(1-a^2\lambda/4)&C_a\end{pmatrix},
 \qquad a=hd,\quad C_a=1-a^2\lambda/2 .
\]
Repeat the uniform decision word \((0,1,0)\) from opening. The
pre-update shares are \(1,1,5/6\) and the count returns to zero.
Set \(a=1/3,\ b=5/18\). The product \(P(b)P(a)^2\) has determinant
one and trace
\[
 2C_b(2C_a^2-1)-2C_aab\lambda\,[2-(a^2+b^2)\lambda/4] .
\]
Inserting \(9.993977<\lambda<9.993979\) puts the trace between
\(-2.00178\) and \(-2.00177\). One eigenvalue therefore has modulus
greater than one. Repeating that coefficient word gives unbounded
homogeneous products.

Any finite prefix has admissible reports under ideal continuous meter
errors. For example, start with one vacancy and one double at
nonadjacent homes, all others single, and keep odd allocations in
place for the stipulated finite duration. The independent comparison
signs permit this. The rate errors have full support at each write.
The matrix argument concerns the homogeneous propagator along such
schedules. It says nothing about the probability of indefinite
repetition, the actual growth of the forced noisy records or their
typical stopping time.
