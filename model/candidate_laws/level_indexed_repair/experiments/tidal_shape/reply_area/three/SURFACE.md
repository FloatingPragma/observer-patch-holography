# The boundary seen from three neighbours

Use the [registered work survey](PLAN.md). At X and Y, put the three displacements from the observer to its neighbours in the columns of $F$. Enclose the neighbours in the **least-volume ellipsoid centred on that observer**. In coordinates $u$ with displacement $Fu$, an enclosing ellipsoid $u^T M u\le1$ requires $M_{ii}\le1$. Hadamard’s inequality gives $\det M\le1$, with equality only at $M=I$. Thus the chosen region is the image of the unit ball by $F$. This choice uses only the work ruler.

Let $G=F^TF$, $V=\det G$ and $Q$ be the sum of the three principal minors of order two. Since $G\mathbf1=\mathbf1$, its eigenvalues are $1,x,y$ with $xy=V$ and $x+y=Q-V$. Both ellipsoids have volume $4\pi\sqrt V/3$. The flat triangle through the neighbours has area $\sqrt{3V}/2$ at both centres. Indeed the squared area of the corresponding parallelogram is $\mathbf1^T\operatorname{cof}(G)\mathbf1=3V$.

## Why the curved surface shrinks

An oriented surface element of the unit sphere with normal $n$ gains the area factor $\sqrt{n^T C n}$ for $C=\operatorname{cof}(G)$. Integration gives

$$A(Q,V)=\pi\int_0^\infty\left(1-D(t)^{-1/2}\right)t^{-3/2}\,dt,\qquad
D(t)=\det(I+tC)=(1+tV)(1+t(Q-V)+t^2V).$$

To verify the constant, take a standard three-dimensional Gaussian $Z$. Its direction is uniform, independent of radius, with mean radius $2\sqrt{2/\pi}$. Apply $\int_0^\infty(1-e^{-tz/2})t^{-3/2}dt=\sqrt{2\pi z}$ to $z=Z^TCZ$. The Gaussian exponential averages to $D(t)^{-1/2}$.

At fixed $V$, $D$ increases linearly in $Q$ at every $t>0$. Thus $A$ increases strictly and is strictly concave. The [two readings](PLAN.md) give $V=1974/12110$ and $Q_X,Q_Y$ equal to $11786/12110,11768/12110$. Hence $A_Y<A_X$. Their areas are approximately 7.10594994 and 7.10183374 in work units.

## A fixed gain and its test

Put $L=\ln(3/2)$ and let $H$ be the conditional door entropy given the three neighbour reports. When the contact pair and triple readings agree with the corresponding minors, the [contact bound](../four/turns/ENTROPY.md) and the tangent at X give, for $\eta=L/A_Q(Q_X,V)>0$,

$$H+\eta A\le\ln3+V\ln(9/8)+\eta A_X-LQ_X.$$

Equality holds at X for uniform available choices. The [stationarity lemma](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) then gives $\dot H+\eta\dot A=0$ along a differentiable two-sided family at that volume. The two centres give a finite comparison. With $\eta\approx0.14645507$, Y attains the contact bound and its slack in X’s surface bound lies between $1.6562404000$ and $1.6562404001$ times $10^{-7}$ nats. Strict concavity explains the positive slack.

Can one gain work at both centres? Suppose each admits a differentiable two-sided variation with fixed $V$, the same contact bound and nonzero $\dot Q$. At either centre the contact bound is attained, hence $\dot H=-L\dot Q$ even if neighbouring configurations fall short. Stationarity with area would require $\eta=L/A_Q$. Strict concavity gives

$$\eta_Y\approx0.14637460 < (H_Y-H_X)/(A_X-A_Y)\approx0.14641484 < \eta_X\approx0.14645507.$$

Thus a coefficient fitted to the two endpoints fails *both* local derivative tests on such families. The two records alone supply no such variations.

## Which comparison transfers?

Let $P(n)$ be the projected area normal to a unit vector $n$ in the work chart. The two projected axes have squared area factor equal to the determinant of the restriction of $FF^T$ to the plane perpendicular to $n$. Thus $P(n)^2=\pi^2 n^T\operatorname{cof}(FF^T)n$. For any three orthonormal directions, even chosen separately at each centre,

$$\sum_i P(n_i)^2=\pi^2 Q,\qquad H+\frac{L}{\pi^2}\sum_i P(n_i)^2=\ln3+V\ln(9/8)$$

at both measured centres. This is exact because the trace of the cofactor is the same for $FF^T$ and $G$. Squared projections have units of area squared. Their sum decreases by $18\pi^2/12110$ from X to Y. This is a consequence of the chosen ellipsoid and a prediction for an independent projection test.

A physical interpretation needs an independent range test of this boundary, proper units and a gain that transfers between observers. For example, in every bearing the projected area times the radial distance to this ellipsoid must equal $\pi\sqrt V$. A family of physical variations and the gravitational response remain open.

## Numerical certificate

Run `python3 -IBS surface.py`. The [rational check](surface.py) integrates by parts for $A$ and differentiates under the integral for $A_Q$. Both use $\pi t^{-1/2}D^{-3/2}$ times $D'$ and $(1+tV)/2$, respectively. Set $t=3z/(1-z)$ and $P=(1-z)^3D$. At each reading $1-P$ has positive nonconstant coefficients, zero constant and $P(9/5)>1/7$. Thus the nonnegative series for $P^{-3/2}$ sums to less than 19 at $9/5$. On $[0,1]$ the tail from degree 80 is at most $19(5/9)^{80}$. The recurrence follows from $2Pf'=-3P'f$ for $f=P^{-3/2}$. Integrate each term against the remaining positive weights. Alternating arctangent and positive inverse hyperbolic tangent series enclose $\pi\sqrt3$ and $L$.
