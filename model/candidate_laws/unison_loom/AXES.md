# Two independent directions on one Loom hexagon

**1 · Repair and 2a · Observer measurements.** On the first active write,
homes 0 and the last home can compare the six opening contrasts around
a hexagon and the two quadratures of its two-level loop trace. The
contrasts specify two unit vectors in four real dimensions. For any
target pair, some hexagon has positive probability of approaching
both targets to any positive tolerance in the ideal Loom law.

This is a support result. The [eight settlements](manifest.json)
supply the layouts. The proof uses the [pulse and noise
calibration](law.py). It gives no choice of the draws to a home,
no exact point mass and no lower bound on the number of hits in a
finite archive. Loom is a candidate. The final law remains open.

## What a receiver can compare

Use the [reader's traversal](reader.py), starting at the least home
of the ring and visiting its smaller ring neighbour first. For an
edge traversed from lower to higher home use
\(t=z=\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\), with \(s=1/3\).
Use \(t=-z\) in reverse. On the two-level block the opening turn is
\(e^{-it/2}U_p(t)\), where

\[
 U_p(t)=\exp(-it\,m_p\cdot\sigma/2)
\]

uses the [registered axes](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) and Pauli matrices.
Let the ordered products of the first and last triples, latest turn
on the left, be \(X\) and \(N^\dagger\) after removing these phases.
Write \(X=x_0 I-i\mathbf x\cdot\sigma\) and likewise for \(N\).
Both four-vectors have unit norm. If \(b\) is the complex trace
report of this block, then

\[
 E\left[\tfrac12\Re(e^{i\sum t/2} b)\mid z\right]
    =\tfrac12\operatorname{tr}(N^\dagger X)=n\cdot x.
\]

The two independent quadrature errors have variance \(1/s\) each,
so the displayed statistic has conditional variance \(1/(4s)\).
This is a prediction for one calibrated detector. The vectors are
functions of the settings. The result supplies neither a length unit
nor an identification of the directions with spatial locations.

## Which orders occur

Let \(A,B,C\) permute ports 0, 1 and 5. The [tests](test_axes.py)
authenticate the home records and check that each of the four L1
layouts has 30 hexagons and each L2 layout has 150. In each layout
the set of words is exactly all twelve words of the forms
\(ABCABC\) and \(ABCBAC\). Every ring uses six distinct edges.
Pentagons play no part.

The [refinement](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) and [colour rule](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py)
explain these orders. At an old corner the cyclic order, least home
and choice of neighbour persist because children of each home form a
consecutive group in address order. The edge to the new midpoint has
the old edge's colour difference. At a new midpoint let the endpoints
have colours \(p,q\). Let \(r,s'\) be the opposite colours in the
earlier and later parent triangle. Start at the earlier parent's
earlier endpoint child, naming this endpoint p. The central child
precedes the adjacent parent's children. The six successive XORs
that index the ports are therefore

\[
 q\oplus r,\quad p\oplus r,\quad p\oplus q,\quad
 p\oplus s',\quad q\oplus s',\quad p\oplus q .
\]

The two choices for \(s'\) give the two words. Thus all twelve
orders present at L1 persist at every later level.

## An explicit inverse

Take one order with axes \(a,b,c\). Their pairwise inner products
are \(-1/\sqrt5\). Let \(R_X\) denote the ordinary three-dimensional
rotation induced by conjugation by \(X\). To solve
\(X=U_C(\gamma)U_B(\beta)U_A(\alpha)\), first put
\(u=R_X a\). The first turn fixes a and the last fixes c. Consequently

\[
 c\cdot u=c\cdot R_b(\beta)a
 =\tfrac15+\tfrac45\cos(\beta-\delta),\qquad
 \delta=\operatorname{atan2}(c\cdot(b\times a),c\cdot a-1/5).
\]

Hence the image is exactly \(-3/5\le c\cdot u\le1\).
Within this interval choose
\(\beta=\delta+2\arcsin(\|u-c\|/(2\sqrt{4/5}))\).
Turn \(R_b(\beta)a\) onto u about c, using the signed angle
\(\gamma\) between their transverse projections. At \(u=c\) use
zero. The remainder \((U_C U_B)^\dagger X\) fixes a by conjugation.
It has form \(wI-iv a\cdot\sigma\), so
\(\alpha=2\operatorname{atan2}(v,w)\). This recovers the spinor
sign even when \(X\) and \(-X\) induce the same spatial rotation.

Fix **any** last port C. The two other axes \(a_1,a_2\) satisfy

\[
 \max_j c\cdot R_X a_j\ \ge -\|a_1+a_2\|/2
 =-\sqrt{(1-1/\sqrt5)/2}>-0.526 .
\]

If the larger value exceeds 0.99, the corresponding rotated axis
lies within \(\sqrt{0.02}\) of c. The other value then differs from
\(-1/\sqrt5\) by less than \(\sqrt{0.02}\). In either case one
choice lies in \([-0.59,0.99]\), away from both degeneracies.
Choose independently for \(X\) and \(N^\dagger\). The required word
is present by the layout check. A single preassigned order can fail,
for example when \(R_Xa=-c\).

## Positive probability

Given a first active write and the layout, the six contrasts are
independent standard normals. The decision to open this write precedes
the draws. There is no conditioning on future transfers or the stopping
count. In [axes.py](axes.py), `solve(info, x, n, last=5)` returns the
corner, word, edge addresses, reversal flags and six native contrast
centres \(z_i\). Inputs may be unit four-vectors or SU(2) matrices.

For a quaternion chord tolerance \(\rho>0\), set \(d=2\rho/3\).
Each individual turn moves by at most half its angle change in chord
distance. Quaternion multiplication by a unit quaternion preserves
distance. The open box of half-width d around the six centres
therefore suffices for both halves. Its probability is at least

\[
 (2d/\sqrt{2\pi})^6\exp\left[-\tfrac12\sum_i(|z_i|+d)^2\right]>0 .
\]

The bound may be extremely small. The tests use synthetic target
directions and compare the inverse with the original five-level
pulses, including reversals and both singular endpoints.

~~~sh
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_axes.py
~~~
