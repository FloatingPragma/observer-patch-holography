# What must a late observer see in the galaxy pattern?

**A growing record alone gives too little information.** A
late observer can compare the angular size and the redshift
width of the same kind of acoustic feature. With a single
ruler and [the distance readings below](#does-the-bend-require-a-flat-chart),
these measurements require the radial distance per unit
logarithmic redshift to bend down somewhere. This holds for
all three signs of constant spatial curvature before the
first antipode in the spherical case. Every constant
power of \(1+z\) fails this test. The result uses no cosmic age,
absolute ruler length or fitted expansion history.

**The nearest bin adds a stronger constraint.** Including
its angle-averaged distance [requires a rise and a fall](#must-the-radial-reading-turn)
of the radial reading as redshift increases. Two positive
profiles below reproduce all thirteen measured distances
at their central values yet give opposite signs of the
local change at the midpoint of each interval.

This is a constraint from human measurements on proposed
decoders for Unison Spindle. Spindle has yet to predict the
paired readings. The final law has not been found.

[Calculation](sky_shape.py) · [All pairs](sky_shape.json) ·
[Independent checks](test_sky_shape.py) · [Finite algebra](SkyShape.lean)

## 2a · The late observer's measurements

Use the [DESI DR2 analysis](https://arxiv.org/abs/2503.14738)
and the [released means and covariance](https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2)
with [both input digests](early_sky.py). These are compressed
distance estimates with survey, ruler and reconstruction
assumptions. Take the six redshifts with both measurements.
The single angle-averaged distance at 0.295 cannot supply the
pair. Follow the row labels because the order reverses at 2.33.

* \(M=D_M/r_d\) measures transverse distance in acoustic rulers.
* \(H=D_H/r_d\) measures radial distance per redshift in the
  same rulers. Here \(H\) denotes a distance.
* Put \(u=\log(1+z)\) and \(S=(1+z)H\). Then \(S\) gives the
  radial distance per unit \(u\). Zero redshift is the local
  comparison of spectral periods. It sets no origin of time.

Assume one ruler and an observer-centred flat distance chart,
\(M(0)=0\) and \(dM/dz=H\). Thus \(M(a)=\int_0^a S(u)\,du\).
Compare the radial readings at \(a<b\) with the transverse
reading at \(a\). There is no interpolation between bins in
the following test.

## A test on three readings

If \(S\) is convex, the straight line through the two radial
values, continued back to zero, lies **below** the curve on
\([0,a]\). For \(u<a\) this follows by comparing the slopes
of the secants from \(u\) to \(a\) and from \(a\) to \(b\).
The area under that line cannot exceed \(M(a)\). Hence

\[
 w=\frac{a^2}{2(b-a)},\qquad
 C=(a+w)S(a)-wS(b)-M(a)\le 0.
\]

For \(z=0.934\) and \(2.33\), \(S(a)=34.119\),
\(S(b)=28.743\) and \(M(a)=21.576\), rounded here. The
line requires at least 24.656 rulers at the nearer redshift.
The measured excess of that requirement is **3.081 ± 0.510**
rulers. This is the only one of the fifteen pairs with a
positive lower bound in the joint test below.

For twice continuously differentiable \(S\) we can quantify
the bend. Suppose \(S''\ge -K\) throughout \([0,b]\). Add
\(Ku^2/2\) to make the profile convex and add \(Ka^3/6\)
to its integral. The [corrected contrast](SkyShape.lean)
must be nonpositive, giving

\[
 C\le \frac{K a^2(3b-a)}{12}.
\]

The joint lower bound on \(C\) exceeds 1.039. Somewhere in
the interval \(S''<-9.71\) in ruler units per cubed unit of
logarithmic redshift. This is a derivative along the observed
distance relation. No time derivative of an observer's volume
has been measured.

### How much change in the chart would matter?

Write \(C=P-N\), with \(P=(a+w)S(a)\) and \(N=wS(b)+M(a)\).
Allow the three positive readings that enter the geometric
relation to differ independently from their true survey
means by fractions of at most \(e\). Even in the adverse
directions the corrected contrast is at least
\(C-e(P+N)\). Restoring convexity requires a fractional
allowance above **1.52%** for at least one of the three inputs
at the joint bound. This is a necessary allowance. It gives
no guarantee that all pairs would then agree. For example,
when only the transverse relation changes, the integrated
radial distance must exceed the measured transverse distance
by more than 1.039 rulers at this pair under convexity.

### Joint uncertainty

Treat the released vector \(d\) as Gaussian with the supplied
covariance \(V\) and the bin redshifts as fixed. For every
pair take the coefficient vector \(c\) of \(C\) in the original
ordering. Use \(c^\top d-4\sqrt{c^\top Vc}\) as a lower
bound on its mean. Keep the covariance of transverse and
radial measurements even within the same bin.

For \(g\) the coefficients of \(P+N\), obtain a lower bound
on the ratio of the two means by inverting the same one-sided
comparison with \(c-tg\). At the true ratio the contrast has
zero mean. The observed denominator exceeds four standard
errors in all pairs. The lower root of

\[
 ((c-tg)^\top d)^2=16(c-tg)^\top V(c-tg)
\]

has positive unsquared contrast. A smaller true ratio would
give an upward error exceeding four standard errors there.
The reader checks the root and a second implementation
brackets it directly. The thirty lower bounds together cost
at most \(30\Phi(-4)<0.001\) by addition of tail probabilities.
The test is retrospective. This allowance covers these two
families under the compressed Gaussian model. It does not cover
survey systematics or a wider search.

## Does the bend require a flat chart?

Keep the same radial reading. Allow transverse distance
to differ from integrated radial distance
\(\chi(u)=\int_0^u S(v)\,dv\). Compare these three maps,
with any radius \(R>0\) in acoustic ruler units, as in the
[survey distance convention](https://arxiv.org/html/2503.14738v2#S2).

\[
 M=\chi,\qquad M=R\sinh(\chi/R),\qquad M=R\sin(\chi/R).
\]

In the last case require \(0<\chi(b)<\pi R\). Assume \(S>0\).
These maps specify how observers compare a transverse ruler
with a radial one. They leave the time dependence free.

Let \(L\) be the area under the same straight line from
zero to \(a\), and \(U=(b-a)(S(a)+S(b))/2\) its area from
\(a\) to \(b\). Put \(g_i=\chi(i)-M(i)\). If \(S''\ge-K\)
for \(K\ge 0\), the corrected profile lies above the extended
line on the first interval and below its chord on the second.
Thus, with \(P=a^2(3b-a)/12,\ Q=(b-a)^3/12\),

\[
 A=L-M(a)\le g_a+KP,\qquad
 J=M(b)-M(a)-U\le g_a-g_b+KQ .
\]

For convexity alone take \(K=0\). In the flat and hyperbolic
cases \(g_a\le 0\), so \(A\le KP\).

For the sphere suppose \(M(b)>(5/3)M(a)\). The nearer
measurement must lie on the increasing part of the sine.
The farther one can be on either side of its maximum.
Then \(g_a=f(M(a))\), \(g_b\ge f(M(b))\), where
\(f(x)=R\arcsin(x/R)-x\). The expansion of
\(f'(x)=(1-x^2/R^2)^{-1/2}-1\) has positive coefficients
starting at degree two. Integration makes \(f(x)/x^3\)
nondecreasing up to the endpoint by continuity. Hence
\(g_b\ge(5/3)^3g_a\). The [finite cancellation](SkyShape.lean)
now gives, for \(k=(5/3)^3-1\),

\[
 kA+J\le K(kP+Q).
\]

The same calculation with power two applies whenever the
nonnegative excess divided by squared transverse distance is
nondecreasing. This last condition only has to hold between
the two readings. The calculation requires no numerical
value of the radius or chosen interpolating curve.

### Joint check for an unknown spatial curvature

For each pair whiten its four distance errors with the
released covariance. A standard normal vector in four
dimensions exceeds radius five with probability
\((1+25/2)\exp(-25/2)\). The fifteen ellipsoids together
miss their means with probability at most 0.000755 under
the Gaussian model. Inside them every linear contrast is
at least its measured value minus five standard errors.
This covers all directions, including the choice of ratio,
in this separate retrospective check. No independence
between pairs is needed.

Only the pair at 0.934 and 2.33 resolves the bend across
all three maps. The lower bound on \(M(b)-(5/3)M(a)\)
is 0.0488 rulers rounded down. The following numbers are
lower bounds on the required \(K\) in ruler units per
cubed unit of log redshift.

| Distance rule | Contrast divided by allowance | Lower bound |
|---|---|---:|
| Flat or hyperbolic | \(A/P\) | 4.94 |
| Spherical | \((kA+J)/(kP+Q)\) with \(k=98/27\) | 3.46 |
| Quadratic growth of the excess or faster | Same with \(k=16/9\) | 0.17 |

Thus a different constant curvature alone cannot restore a
convex rate. The quadratic margin is small. The bounds use
the survey covariance and fixed bin redshifts. They do
not cover an evolving ruler, conjugate images, altered
spectral calibration or a different radial observable.

## 2b · Consequence for a proposed clock

Suppose observers identify repeated emissions, agree on a
spectral period in local ticks and reconstruct a common
positive rate \(n(k)\) on comparable routes. Here \(k\)
indexes the proposed signal path towards the receiver.
It is an additional hypothesis that \(1+z=n(k_r)/n(k)\)
and integrated radial distance is \(A(k_r-k)\) with constant
\(A>0\). A repaired record or a growing list of origins
by itself supplies neither relation. For \(n'>0\) these
assumptions imply

\[
 B=n/n',\qquad S=A B,\qquad
 \frac{d^2 S}{du^2}=S\big[(B')^2+B B''\big],
\]

where primes on \(B\) use the path index \(k\), since
\(dk/du=-B\). Thus **\(B^2\) must fail convexity** somewhere
for a smooth decoder of this kind. This gives a test of a
candidate rate before choosing an absolute calibration.

* Any single power \(n(k)\propto(k-k_*)^p\), \(p>0\), gives
  \(S\propto e^{-u/p}\). An exponential rate gives constant
  \(S\). More generally any positive sum of powers of \(1+z\)
  in **the radial response** is convex in \(u\).
* For the [linear plus quadratic count](GROWING_VIEW.md#distance-and-volume-from-the-galaxy-pattern),
  normalize \(n(k_r)=1\). With \(n=\alpha k+\beta k^2\),
  \(\alpha,\beta\ge0\), the response is proportional to
  \(e^{-u}/\sqrt{\alpha^2+4\beta e^{-u}}\). Put
  \(r=4\beta e^{-u}/(\alpha^2+4\beta e^{-u})\).
  Direct differentiation gives
  \(4S''/S=1+3(1-r)^2>0\).

These are tests of the joint assumptions. A different
propagation law, ruler or spectral response could change the
conclusion about \(n\). Neither de Sitter nor a matter and
vacuum model enters the bound.

## Must the radial reading turn?

Yes, under the same three distance rules and one more
measurement. The nearest bin gives only the angle-averaged
distance. Its [survey definition](https://arxiv.org/html/2503.14738v2#S2)
in acoustic units is \(V^3=z_0 M(v)^2 S(v)/(1+z_0)\),
where \(z_0=0.295\), \(v=\log(1+z_0)\) and \(V=D_V/r_d\).
Write \(b=\log(1+2.33)\) for the farthest bin. Use

\[
 B = V\left(\frac{1+z_0}{z_0v^2}\right)^{1/3},
 \qquad \beta = \left(\frac{\sin v}{v}\right)^{2/3},
 \qquad C_0=B/\beta .
\]

Let \(m\) be the minimum of the positive continuous \(S\)
on \([0,v]\). For any \(0<t\le\min(m,M(b))\), the integrated
distance at the near bin is at least \(vt\). In the flat and
hyperbolic charts \(M(v)\ge vt\). On the sphere \(R\ge M(b)\ge t\).
The sine on the interval from \(vt/R\) to \(\chi(b)/R<\pi\)
takes its minimum at an endpoint. The farther endpoint gives
\(M(b)\ge t\). The nearer gives
\(R\sin(vt/R)\ge t\sin v\) by concavity. Thus even beyond
the equator \(M(v)\ge t\sin v\). Since \(S(v)\ge t\), the
volume reading implies \(B\ge\beta t\).

Consequently, if \(M(b)>C_0\) then \(m\le C_0\).
At an interior bin \(a\), test the minimum of three contrasts

\[
  S(a)-C_0,\qquad M(b)-C_0,\qquad S(a)-S(b).
\]

A positive lower bound on that minimum is a lower bound
on **both** \(S(a)-m\) and \(S(a)-S(b)\).
[Lean](SkyShape.lean) checks this last elimination for
rational bounds. A continuous profile has an interior
maximum between a point attaining the near minimum and
the far bin. If differentiable, it rises somewhere before
\(a\) and falls somewhere after \(a\). The peak need not
be at the measured bin.

### How strong is the evidence?

The rescaled near reading is \(B=32.044\) and
\(\beta=0.992586\). At \(z=0.934\) the contrasts are
\(1.836\pm0.497\), \(6.706\pm0.615\) and
\(5.376\pm0.514\), with one standard error each.
Use the same Gaussian model and full covariance. Subtract
3.6 standard errors from each contrast and take the
minimum. This bounds the minimum of their means. If the
bound exceeds the true minimum, the particular contrast
attaining that true minimum has exceeded its own mean by
more than 3.6 standard errors.

There are five possible interior bins. The chance of any
such miss is at most \(5\Phi(-3.6)<0.000796\). Only the
bin at 0.934 gives a positive bound, **0.0469** rounded
down. Equivalently, test each bin with the largest of
its three one-sided tails and multiply the smallest of
those results by five. The adjusted tail is 0.000551.
This retrospective allowance covers the five centres
with the near and far endpoints fixed. It is separate
from the bend tests. The margin is small and the checks
use overlapping data. Survey systematics, a changing
ruler or a different propagation rule could matter.

### Which clock would turn this into an acceleration?

The independent variable here is a measured spectral
shift. Suppose in addition that observers establish a
common proper time parameter \(\tau\) along the emitting
family, \(1+z=1/A(\tau)\), and a signal law
\(d\chi=-c\,d\tau/(r_d A)\) with constant \(c/r_d\).
For an expanding description with \(\dot A>0\),

\[
 S = \frac{c}{r_d\dot A},\qquad
 \frac{dS}{du}=\frac{c\,A\ddot A}{r_d\dot A^3}.
\]

Under these extra hypotheses the two slopes imply both
signs of acceleration. No origin of \(\tau\) is needed.
The observations alone give the turn in the distance
relation. Establishing those extra hypotheses from
Spindle instruments remains open.

## How much of the history is identifiable?

The paired means do not even fix the sign of \(S'\) at the
midpoints in \(u\). Include \(M(0)=0\) and choose \(S(0)\)
equal to the first radial value. On each interval rescale
the coordinate to \(t\in[0,1]\). Let the endpoint rates be
\(L,R\), the required mean be \(\Delta M/\Delta u\),
\(D=\Delta M/\Delta u-(L+R)/2\) and \(T=64|R-L|+32\).
Construct two profiles

\[
 S_\pm=L+(R-L)(10t^3-15t^4+6t^5)
 +t^3(1-t)^3[140D\ \pm T(2t-1)] .
\]

The smooth step has mean one half. The bump has integral
\(1/140\) and the odd tilt integrates to zero. The first
two derivatives vanish at both ends, so the pieces give
twice continuously differentiable profiles. The bump is at
most \(1/64\). Therefore each profile is bounded below by
\(\min(L,R)+(140\min(0,D)-T)/64\), above 22 on every interval.
At the midpoint the two derivatives in \(t\) are
\(15(R-L)/8\pm T/32\), of opposite signs. The profiles are
constructed examples using the data. For instance, a quarter
of the way from 1.484 to 2.33 in log redshift lies at
\(z=1.67285\). At that point the two values of \(D_H/r_d\)
are 11.603 and 11.035. This comparison concerns these two
curves only, with the six paired means held fixed. A survey
over a broad redshift window would need the response averaged
over that window.

To match the volume reading too, insert the near bin
with \(S(v)=B\), \(M(v)=vB\) and set \(S(0)=B\).
This choice gives the measured \(V\) exactly in the flat
chart. Apply the same construction to all seven intervals.
Both profiles remain above 22 and again have opposite
midpoint slopes in each interval. The test integrates
each degree-seven piece by four-point Gaussian quadrature
and recovers all thirteen central values.

The outstanding forward test is for named receivers to
recover a spectral shift and the angular and radial ruler
measurements from the same transported records. That test
must include detector delays and a second spectral period.
Then the paired contrast is a prediction to check against
the human readings.

~~~sh
python -B -m model.candidate_laws.unison_spindle.sky_shape
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/test_sky_shape.py
~~~
