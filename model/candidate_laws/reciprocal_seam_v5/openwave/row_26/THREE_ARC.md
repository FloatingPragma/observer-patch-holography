# Three stations can detect a term linear in radius

**2b · Conditional test for OW-26 and OW-27.** A, B and C identify
two successive marks on the same outward light path. Each records
the propagation angle from its outward radial and the proper interval
between the marks. With one independently measured azimuth gap about
the source centre, AB, they can separate compact, uniform and linear
terms. They predict the second gap BC before reading it. They need
neither an echo nor a fourth station.

**2a · Scope.** These are [synthetic comparisons](three_arc.json).
The [v5 signs](RAY_TRANSPORT.md) do not establish this direction
measurement. The test needs stationary observers with common rate
calibration, a centre, matched oblique signals and the metric below.
It supplies neither absolute length nor the relation of mass to
independently measured source energy.

## Identification

Use the [static spherical line element and angle law](OPTICAL_RAY.md)
with $x=r_A/r$ and
$$
 f(x)=1-2Mx-L/x^2-2H/x,\qquad
 (M,L,H)=(m/r_A,\Lambda r_A^2/3,h r_A).
$$
The additional term in $f$ is $-2hr$. It adds a constant to the
angular derivative of $\cos\beta$, so the harmonic sign alone
misses it. Put $Q=q/r_A>0$ for dimensionless impact. From angles
$\beta_i$ and spacings $t_i$ obtain
$x_i=t_A\sin\beta_i/(t_i\sin\beta_A)$, in order $1>a>b>0$.
A common time gain cancels. On the whole arc require
$$
 0<S_Q(x)=\sin^2\beta(x)=Q^2(x^2-2Mx^3-L-2Hx)<1.
$$

At fixed $Q$, the three values determine the cubic because its
quadratic coefficient is fixed. Indeed any two fits differ by
$$
 S_2-S_1=-\frac{Q_2^2-Q_1^2}{d}R(x),\quad
 R(x)=(x-1)(x-a)(x-b),\quad d=1+a+b.
$$
This follows from the three roots and the quadratic coefficient.
[Lean](ThreeArc.lean) checks the coefficients and sign.
For $Q_2>Q_1$ the difference is positive on $(a,1)$. Thus
$$
 F(Q)=\int_a^1\frac{Q\,dx}{\sqrt{1-S_Q(x)}},\qquad
 F(Q_2)-F(Q_1)\ge(1-a)(Q_2-Q_1).
$$
The measured AB gap fixes at most one admissible $Q$. Integration
over $[b,a]$ gives the reserved BC prediction. With both gaps withheld, every
strictly admissible fit admits nearby fits by continuity.

If the fit $Q_0$ imposing $H=0$ is admissible, the linear coefficient
gives $2Q^2H=(Q^2-Q_0^2)(a+b+ab)/d$. Hence **the AB residual
$F(Q)-F(Q_0)$ has the sign of $H$**, regardless of $M,L$.
An inadmissible zero-term fit fails the domain check directly.

## Precision and controls

At fixed inclinations and spacings an AB error $e$ allows an impact
error at most $e/(1-a)$. If $1-S_Q\ge\delta>0$ on BC for both
solutions, it holds between them by affinity in $Q^2$. Differentiating
the BC integral bounds its prediction error by
$$
 \frac{(a-b)e}{(1-a)\sqrt\delta}
 \left(1+\frac{Q_{\max}^2(1-b)(a-b)^2}{4d\delta}\right),
$$
using $|R|\le(1-b)(a-b)^2/4$ there. Add the independent BC reading
error. Uncertain inclinations or relative clock rates require a
separate joint error analysis.

The [calculation](three_arc.py) uses $a=.8,b=.6,Q=.93,L=.04$,
all nine combinations of $M=-.02,0,.06$ and $H=-.03,0,.03$,
and an admissible search bracket $[.25,1.6]$. The
[checks](test_three_arc.py) bound $S'_Q>0$ on BC and
$S_Q(a)<.58$ throughout this bracket by rational arithmetic.
Thus the prediction allowance is below $1.56e$ for $e>0$.
Each nonzero linear term misses the zero-term AB forecast by
more than .0109 radians. All nine BC forecasts agree within
$10^{-11}$ radians numerically. A control outside the cubic family adds
$.05[4(a-x)(x-b)/(a-b)^2]^4$ to $S$ on BC alone. This preserves
every input and changes BC by over .003 radians.

From the repository root run
`python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_26.three_arc`.
