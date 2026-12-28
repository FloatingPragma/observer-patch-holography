# How well can straight ranges represent the delivered routes?

**Janus v1 · 2b.** Listeners infer which homes exchange signs from the [two sums in each delivery](README.md). Suppose they try to draw those routes with points so that straight distances reproduce the fewest contacts between homes. Let them choose any number of Euclidean coordinates and one common scale. On both tested charts the best drawing by worst relative error spans **exactly three** dimensions. It puts every point on a sphere. Even this drawing misses some distances by more than a quarter.

The objective is a choice of decoder. The contacts come from settled records. The screen wiring is supplied by the law. This test measures neither independent ranges nor a filled volume. The [clock calculation](CLOCK.md) explains when return delays could be proportional to contact counts. The final law remains open.

[Reconstruct the contacts](trial.py) · [Integer identities](incidence.py) · [Bounds](ranges.py) · [Coordinates](embedding.py) · [Checks](test_ranges.py)

## The prediction and its error

Let $d$ count the fewest contacts. For a placement $x$ use the ratios $\|x_i-x_j\|/d(i,j)$ for every distinct pair. Minimize their largest divided by their smallest. Call the optimum $K$. Coincident homes have infinite distortion. Equivalently minimize the maximum absolute relative error after a common rescaling. It is $(K-1)/(K+1)$ because the two extreme ratios then miss one by equal amounts.

| Homes | Farthest contacts | Optimal $K$ | Least worst relative error |
| ---: | ---: | ---: | ---: |
| 20 | 5 | 1.78411045 | 28.164% |
| 80 | 11 | 1.91990839 | 31.505% |

The bound applies to every real inner product space. It excludes using the shortest delivery routes as exact Euclidean ranges. A medium with restricted routes, a curved metric and distances measured by other signals remain possible. Choosing this drawing does not make the points free bodies or the three coordinates physical space.

## Read the two charts

The [integer checks](incidence.py) enumerate five-contact cycles. On 20 homes there are twelve pentagons and each home lies on three. On 80 homes there are twelve disjoint pentagons. Each remaining home, called a hub, touches one member of each of three pentagons. Each member touches just one hub. In both cases write $E$ for the twenty by twelve incidence matrix of the triples. Index a triple by $f$ and a pentagon by $v$.

Two triples are adjacent when they share two pentagons. This is the 20-home chart. On 80 homes the edges are the spokes from each hub $f$ to its members $(f,v)$ and the edges along each pentagon. Consecutive members of a pentagon have adjacent triples. Each chart has a unique farthest partner $i^*$ for every home $i$. This pairing is an isometry and takes every edge to an edge.

### The twelve directions

Write $A$ for the twelve by twelve adjacency matrix of pentagons sharing a triple. Let $J$ have all entries one. Put $B=A^2/2-A-5I/2$ and $P=J-I-A-B$. The checks give

$$
 E^TE=5I+2A,\qquad P\ \text{an opposite pairing},\qquad
 A^2=5I+2(A+B).
$$

On vectors perpendicular to constants, $A^2=3I-2P$. Thus the largest eigenvalue there is at most $\sqrt5$. Put $G=I-P+(A-B)/\sqrt5$. The checks verify $G^2=4G$ and $AG=\sqrt5 G$. Its trace is twelve. It is the Gram matrix of twelve unit vectors $m_v$ in three coordinates. The $\sqrt5$ eigenspace has dimension three. Indeed $P$ has six negative directions and on those $A$ has eigenvalues $\pm\sqrt5$ with equal multiplicity by rationality of the characteristic polynomial. No other directions have either eigenvalue.

Set

$$
 c^2=(5+2\sqrt5)/15,\quad s=\sqrt{1-c^2},\qquad
 n_f=\frac1{3c}\sum_{v\in f}m_v
$$

with $c>0$. Each $n_f$ is unit. Its dot product with each incident $m_v$ is $c$, and the mean of the five incident $n_f$ at $v$ is $c m_v$ by the formula for $E^TE$. Opposite indices give opposite vectors on both charts. The twenty $n_f$ span three dimensions by the same eigenvalue identity.

### A bound shared by all drawings

Rescale a candidate until its longest edge has length one. No ratio can exceed one by the triangle inequality. If every inverse ratio is at most $K$, then $\|x_i-x_{i^*}\|\ge L/K$ where $L$ is the chart diameter. Replace each $x_i$ by $(x_i-x_{i^*})/2$. This keeps all edges at most one by the isometry. Each resulting point has norm at least $L/(2K)$. It suffices to bound the minimum norm of these opposite points. Other distances need checking only on the proposed optimum.

## Twenty homes

The adjacency matrix $C$ of triples satisfies $EE^T=C^2+2C$. On centred vectors $EE^T$ has largest eigenvalue $5+2\sqrt5$. Thus the largest nonconstant eigenvalue of $C$ is at most $\sqrt5$, attained on the columns of the $n_f$ since the other root is less than $-3$. Opposite points are centred. Summing squared lengths over the thirty edges gives

$$
 (3-\sqrt5)\sum_f\|x_f\|^2\le\sum_{f\sim g,\ f<g}\|x_f-x_g\|^2\le30 .
$$

The minimum radius is at most $a=\sqrt{3(3+\sqrt5)/8}$. Take $x_f=a n_f$. Adjacent triples have dot product $\sqrt5/3$ by the shared pair of directions, so all edges have length one. The distance checks below give $K=5/(2a)$.

## Eighty homes

Each hub has three spokes and each member belongs to one ring of five. Compare the cost of the spokes with the variation permitted around a ring. On the sixty incidences let $h$ repeat the relevant hub position and let $x$ give the member position. Use root mean square norms $U=\|h\|$, $V=\|x\|$ and let $Q$ average within rings.

The hub positions are centred. The same bound on $E^TE$ gives $\|Qh\|\le cU$ since averaging between triples and rings uses $E^T/\sqrt{15}$ in normalized coordinates. The five-cycle Laplacian has smallest positive eigenvalue $2-2\cos(2\pi/5)$. Summing the ring edge bounds gives

$$
 \|(1-Q)x\|\le b=\sqrt{(5+\sqrt5)/10}=as.
$$

Let $R$ be the root in $(2.8647200251,2.8647200252)$ with $Z=\sqrt{R^2-b^2}$ of

$$
 f(R,Z)=1,\qquad f(u,z)=(cu-z)^2+(su-b)^2 .
$$

The [rational check](ranges.py) brackets the root and verifies $Z>cR$, $R>cZ+sb$ and $R>a$. Both partial derivatives of $f$ are therefore positive there. Its positive definite quadratic part also gives strict increase above the corner in the sense that $f(u,z)>1$ for $u\ge R,z\ge Z$ unless both equalities hold. This follows by expanding about the corner. The root is unique within the bracket by the same derivative bounds.

Suppose every radius is at least $R$. Then $U,V\ge R$. Cauchy–Schwarz on the two orthogonal parts gives

$$
 \langle h,x\rangle \le U(c\sqrt{V^2-b^2}+sb).
$$

To see where this bound occurs, take the two component lengths for each vector divided by its norm. Measure their angle from the ring-mean axis in the first quadrant. For $h$ that angle is at least $\arccos c$. For $x$ it is at most $\arcsin(b/V)<\arccos c$. The scalar product is largest at the two closest endpoints.

The mean squared spoke length is therefore at least $f(U,\sqrt{V^2-b^2})\ge1$. Every spoke has length at most one. Equality forces $U=V=R$. In particular no larger minimum radius is possible.

Take

$$
 h_f=R n_f,\qquad x_{fv}=a n_f+(Z-ac)m_v .
$$

The ring mean is $Z m_v$ and the residual has length $as=b$. Each member has radius $R$, every ring edge has length one and every spoke has squared length $f(R,Z)=1$. This gives $K=11/(2R)$ once the intermediate distances pass.

## Every distance and every optimizer

The pairing takes the displayed positions to their negatives. For each intermediate pair, the [certificate](ranges.py) bounds its dot product above by outward rational rounding of positive direction weights and of the signed entries of $G$. It verifies that the squared chord exceeds $(2R d/L)^2$, using $a$ for $R$ on 20 homes. This covers the other 150 and 3000 unordered pairs respectively.

Equality for 20 homes puts all coordinate columns in the three-dimensional top nonconstant eigenspace. Equality for 80 homes saturates the bound on $Qh$ and gives the same conclusion for the hubs. Their positions in either case are linear images of the $n_f$ with a common radius. The twenty symmetric products $n_fn_f^T$ span the six-dimensional space of symmetric three by three matrices. To check this, nine times their Gram matrix has trace 180, row sums 60 and square equal to 24 times itself plus $108J$. Its rank is six. Therefore a linear map preserving their lengths up to one scale is a scaled isometry. On 80 homes equality in the two Cauchy–Schwarz inequalities fixes both components of the member positions from the hubs. This recovers the displayed drawing.

Lastly, projecting to opposite points kept every edge at length one at equality. Two vectors of length at most one can have an average of length one only when they agree. Hence each original edge and its oppositely oriented partner agree. The discarded midpoint $(x_i+x_{i^*})/2$ is constant along every edge. Connectivity leaves only a translation. Thus every optimum agrees up to scale and Euclidean isometry.

## What would actual return signals have to show?

Under [prompt forwarding](CLOCK.md#what-if-a-record-could-travel-as-soon-as-it-arrives) with zero width, the quickest round trip to a home and back would cost $2\tau d$ if both directions use the same stationary network and the remote home replies immediately. Thus the error bounds would apply even after eliminating the unknown launch offsets. There is a smaller local test that needs no equal-cost assumption.

Choose home 79 and its three neighbours 77, 78 and 76. The first two bins of neighbours have the [unique relays](CLOCK.md#what-if-a-record-could-travel-as-soon-as-it-arrives) used in that proof. Under its separation hypotheses the fastest path in either direction between any two of the three goes through 79. Define a pair's range as half the sum of those two travel times. Then each pair of outer homes has range equal to the sum of its ranges to 79. If all ranges were positive Euclidean distances, equality in the triangle inequality would put each pair on opposite rays from 79. Three rays cannot be pairwise opposite. The same test applies at home 19 and neighbours 16, 18 and 17. This conclusion needs only the indicated routes. The two copies in a seal are not a timed reply. A faster independent return between two outer homes would distinguish the cases.

## Which length transfers across the two screens?

A shape fit leaves a choice of length on each screen. Let $\ell_{20},\ell_{80}$ be the straight lengths assigned to one contact in the optimal shapes. Their sphere radii are $a\ell_{20}$ and $R\ell_{80}$. Keeping that contact length fixed gives $R/a\simeq2.04439$. Holding the area per home fixed on round spheres requires the radius to double, since the number of homes quadruples. The two fitted shapes would then require

$$
 \ell_{80}/\ell_{20}=2a/R\simeq0.97829 .
$$

This ratio uses the normalization by contact length, before the separate rescaling to balance relative errors. It becomes a prediction for return intervals only with an independent link from a contact chord to signal time at each size. A change of angular sampling or decoding can also change the chord. There is no measured running of a physical constant here.

## Can this choose a bearing?

The [matching test](test_ranges.py) compares $G$ to the twelve question directions in the reference rule **after** reconstructing it. It finds 120 bijections preserving all pair classes, including opposites. All twelve names can label the first ring. The twenty triples agree across sizes under every one of the 120 matches between the charts. This recovers the pattern of angles from the supplied contact structure. The comparison leaves the physical orientation and the response of an independent bearing instrument open.

~~~sh
python -B -m model.candidate_laws.janus.fields.transit.ranges
d=model/candidate_laws/janus/fields/transit
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_ranges.py"
~~~
