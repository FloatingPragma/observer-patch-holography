# Can expansion or spatial curvature explain the payment paths?

**Changing a common expansion history cannot turn these paths and absences into exact light cones.** This holds for receivers comoving in Euclidean, hyperbolic or round spherical space, even with completely free local clock readings. It tests a proposed interpretation of level-indexed repair v0.1. The final law remains open.

The converse matters for clock design. Allow missed payments inside the light cone and two descriptions can agree on the first elapsed interval and disagree by a factor of two on the next. A clock must add something beyond the order of payments.

## 1 · Settlement and 2a · Seven receivers

This is a deduction from the [recorded panel](RING.md), after the forecast. Use its preparation, fingerprints and matched payment rule. The centre and six corners carry the following addresses in cyclic label order.

| Books | Centre | Corners |
| --- | ---: | --- |
| Complete Level 4 | 612 | 52, 4, 1548, 1620, 900, 972 |
| Complete Level 3, either priority | 2302 | 1502, 1470, 2462, 2526, 1886, 1854 |
| Bounded Level 202 | 1338 | 570, 748, 1604, 2426, 2414, 1326 |

On each set of books [the reader](optical.py) checks exactly these 360 statements. The corners and centre are selected by two tag readings. Their arrangement in a proposed physical space is unrestricted.

* From every mark 0 through 10, each corner reaches each neighbour and the centre four marks later. The centre reaches every corner in the same comparison. There are 264 paths.
* From every mark 0 through 7, each corner fails to reach either corner two places away seven marks later. There are 96 absences.

Run `python -IBS optical.py` here. Stock two fails the original enrolment. The only clocks at this stage count groups of three incoming receipts.

## 2b · What a metric would have to explain

Consider a description
\[
 ds^2=A(\eta,X)^2(-d\eta^2+d\sigma^2),\qquad A>0,
\]
with receivers at fixed points of the spatial metric \(d\sigma^2\). The coordinate \(\eta\) is a variable of the proposed description. Each receiver can assign its marks arbitrary increasing values. This includes any common expansion \(a(\tau)>0\) in \(ds^2=-d\tau^2+a(\tau)^2d\sigma^2\) by setting \(d\eta=d\tau/a(\tau)\).

In these units the shortest possible signal delay is the spatial distance, assuming unrestricted signals on the comparison domain. Indeed causal propagation has spatial speed at most one, and a shortest spatial geodesic traversed at unit speed attains the bound. A recorded path requires the elapsed coordinate interval to be at least that distance. For a missed path allow at most \(q\) times the distance. The test of an exact causal interpretation uses \(q=1\), even allowing equality on both sides. The factor \(A\) cancels from these tests.

### A consequence of just the measured orders

Let \(r_i\) be the distance to the centre, \(\ell_i\) the distance to the next corner and \(D_i\) the distance to corner \(i+2\), with indices modulo six. Put
\[
 M_i=\max(r_i,\ell_{i-1},\ell_i),\qquad b=7/(8q).
\]
Every corner can go out and back in eight marks by any of these three comparisons. Thus its eight-mark spans are at least \(2M_i\). For \(i,j=i+2\) sum the two clocks' eight-mark spans starting at 0 through 6. The same total comes from the two directed seven-mark spans across this pair starting at 0 through 7. Both sums cancel the middle marks as in the [panel proof](RING.md#why-the-bound-holds). Hence
\[
 D_i\ge b(M_i+M_{i+2}).
\]
Also \(D_i\le \ell_i+\ell_{i+1}\). The \(M_i\) cannot all be zero since a pair with zero separation contradicts increasing dates and its two absences.

### Euclidean and hyperbolic spatial distances

In Euclidean space the [six-edge calculation](RING.md#why-the-bound-holds) applies directly. It needs only the neighbour returns and the absences. For a geodesic CAT(0) space, including simply connected hyperbolic space, use [Reshetnyak's majorization theorem, Alexander, Kapovitch and Petrunin, Theorem 9.56](https://anton-petrunin.github.io/book/arXiv.pdf#page=137). Join the corners by shortest segments. The closed polygon has a plane comparison with the same side lengths and no smaller diagonals. In detail the boundary map preserves arc lengths and contracts distances, so each arc corresponding to a shortest side has chord equal to its length. Applying the Euclidean polygon inequality to the comparison gives \(\sum D_i^2\le3\sum\ell_i^2\) in the original metric too. Thus \(q\ge7/\sqrt{48}\).

### Round spherical spatial distances, any radius

The centre comparisons enter here. We show
\[
 q\ \ge\ \frac{7}{8\sqrt{3-\sqrt5}}\ >\ 1.0011 .
\]
This bound need not be sharp.

First the records limit unequal radii even though no symmetry of the placement was imposed. Since
\[
 b(M_i+M_{i+2})\le D_i
 \le M_{i+1}+\min(M_{i+1},M_{i+2}),
\]
we have \(bM_i\le(2-b)M_{i+1}\). Here \(\min(u,v)-bv\le(1-b)u\) for \(0<b<1\). This forces every \(M_i>0\). Using the bound again from the next corner and \(bM_i\le M_{i+1}+(1-b)M_{i+2}\) gives
\[
 M_{i+2}\ge\frac{b^2}{2-b^2} M_i .
\]
Reversing the cycle gives the opposite comparison.

From the centre choose a shortest initial tangent vector \(v_i\) of length \(r_i\) to each corner. Even at an antipode one can choose any such vector. Distances satisfy \(D_i\le|v_i-v_{i+2}|\). In polar coordinates on a sphere of radius \(R\), radial lengths are unchanged and transverse lengths are multiplied by \(R\sin(r/R)/r\le1\) for \(0\le r\le\pi R\). Map the straight tangent segment, which stays inside that ball.

Among \(v_0,v_2,v_4\), some pair has inner product at least \(-|v_i||v_j|/2\). For nonzero vectors this follows by squaring the sum of the three unit directions. A zero vector satisfies the bound directly. For that pair,
\[
 b^2(M_i+M_j)^2\le D_i^2\le M_i^2+M_iM_j+M_j^2 .
\]
Set \(L=b^2\) and \(t=\min(M_i,M_j)/\max(M_i,M_j)\). Then
\[
 L\le 1-\frac{t}{(1+t)^2}
 \le 1-\frac{L(2-L)}4 ,
\]
since \(L/(2-L)\le t\le1\). Thus \(L^2-6L+4\ge0\), giving the bound. With \(q=1\) the polynomial is exactly \(-31/4096\) at \(L=49/64\).

The [volume comparison](OPTICAL_COUNTS.md) tests whether the number of receipts supplies another measurement, allowing any homogeneous expansion history.

## 2b · Why one elapsed-time calibration is insufficient

Suppose service can delay a payment despite causal contact. Use the plane fit with \(q=7/\sqrt{48}\) and mark dates \(\eta=k\) from the panel proof. The entire table is unchanged by either of these positive factors
\[
 A_1=1,\qquad A_2=(\log 2)\,2^{\eta/7}.
\]
Yet a comoving clock reads \(\int A\,d\eta\). At receiver 612 the spans from 0 to 7 and from 7 to 14 are respectively **7 and 7** under the first description, **7 and 14** under the second. Both agree even if the first interval is calibrated independently. For a comparison of two expanding descriptions, take \(A_3=(\log 3)\,3^{\eta/7}/2\) and the second span becomes 21 while the first remains 7.

These are alternative readings assigned to the same payment comparisons. No observer has measured those physical durations. An independent repeatable process at the same three events could distinguish these alternatives by its ratio of elapsed readings. Another count computed solely from the path order has the same value in both. The exclusion concerns the specified comoving signal interpretation. It leaves motion, service, a changing spatial metric outside this class and other propagation laws open. It supplies neither a gravity measurement nor a particle rest energy.
