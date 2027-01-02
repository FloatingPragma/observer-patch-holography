# Can the observers check gravity below the resolution of one tick?

**2b · Conditional test for OW-26 and OW-27.** At inner station I use
areal radius $R$. At B use $2R$. Release a free probe at rest at B.
Let I compare its arrival speed with the pulse spacing and bearing of
a light ray sent the other way. The speed is more sensitive to a weak
source than the clock shift. The cost is the time until arrival.

## First test the radial law

At each shell of radius $r$, use the [moving comparison](VISITOR.md).
Compute two numbers in the same length convention

$$
 m(r)=rj/3,\qquad \lambda(r)=(1-F^2-2j/3)/r^2.
$$

Test whether both are constant across the band. This is equivalent on
the stated static spherical fit with $F>0$ to

$$
 F^2=1-2m/r-\lambda r^2,\quad N\propto F,\qquad
 d^2r/d\tau^2=-m/r^2+\lambda r
$$

for the initial release. Indeed $FA=Q=m/r-\lambda r^2$. Differentiating
$F^2$ gives $d\log F/d\eta=A$, proving the clock relation. The converse
follows from the same identities. This tests the exterior radial form
without assuming it in the local inversion. Finite samples test only
those shells unless the variation between them is bounded independently.

For matched radii with the same $\lambda$, a change of source removes
the background term from the acceleration difference. OW-26 still needs
a **separate** measurement of inertial mass and an implication giving
$\Delta m=G\Delta M/c^2$ with $G$ fixed without the gravity observations.
Estimating $m$ from a release, a clock shift or a visitor tests agreement
between those readings. It does not establish that coupling.

## One source, three reserved readings

Here specialize to constant $m>0$, $\lambda=0$, $e=m/R\le1/8$.
These conditions are hypotheses to verify. At I measure the probe's
inward speed $v$ from opposed pilots at the meeting. At B measure the
spacing ratio $n$ for repeated emissions from I in matched proper units
and the angle $\theta_B$ of the identified outward ray. Then

$$
 v^2=\frac{e}{1-e},\qquad
 n^2=\frac{1-e}{1-2e}=\frac1{1-v^2},\qquad
 \frac{2\sin\theta_B}{\sin\theta_I}=n .
$$

The last two equalities relating $n$ to $v$ and the sines need only
static spherical geometry, the measured radius ratio, and free motion
from rest reaching I. They follow from conservation of $N\gamma$ for
the probe and $r\sin\theta/N$ for light. In particular, if
$x=(1+v)/(1-v)$, the prediction is $n^2=(x+1)^2/(4x)$. No input
gravitational strength enters this comparison. Changing launch speed
without recording it invalidates the first prediction.

The probe gives $v>\sqrt e$, whereas $e/2<n-1<2e/3$ by squaring.
Counting K matched proper intervals accumulates a difference greater
than $Ke/2$ if clocks, propagation and handling are stable. Bound the
**total** uncertainty independently. A bias per interval can also grow
with K. For $y=r/R$ the free probe has
$(dr/d\tau)^2=e(2/y-1)$. Substitution $y=2\sin^2 t$ gives transit time
$(1+\pi/2)R/\sqrt e$ in its own proper time with $c=1$. The clock gain, speed and bend still
need separate uncertainty budgets and a source-off comparison.

## Test bending separately from the endpoint ratio

Register the common radial plane independently. Set $\sin\theta_I=1/2$.
Use the outward branch. Let $\phi$ be the swept azimuth and measure
$\delta=\phi+\theta_B-\theta_I$ relative to a straight track.
Differentiating the conserved sine relation gives
$d\theta/d\phi=-P$. Put $z=R/r$, $u=ez$. Then

$$
 \delta=\int_{1/2}^1
 \frac{1-(1-3u)/\sqrt{1-2u}}{2\sqrt{1-2e-z^2(1-2u)/4}}\,dz .
$$

The numerator is between $2u$ and $3u$. For the lower bound, squaring
gives $(1-2u)^3-(1-3u)^2=u^2(3-8u)>0$. The denominator lies between
$3/2$ and 2 since $z^2(1-2ez)$ increases. Thus
**$3e/8<\delta<3e/4$ radians**. An endpoint frequency comparison alone
cannot stand in for this direction measurement.

## Resolution and scope

As a synthetic example set $e=1/128$. Then $v^2=1/127$ and $n^2=127/126$.
A comparison over 512 proper ticks accumulates more than two ticks.
The [rational replay](visitor.py) bounds the bend between 0.00322 and
0.00325 radians. At $e=2^{-80}$ the speed still exceeds $2^{-40}$, but
the transit takes over $2^{41}$ radius light-crossing times. Verify
that the selected observers live long enough to exchange the records.

These are instrument requirements. They do not assign a compactness
to any OPH level. A smaller screen need not give a stronger detectable
effect. A finite implication from measured premises can predict an
unresolved reading. Extrapolating a fitted example to Level 202 would
require proving that the necessary premises transfer. Use the
[trace error bounds](BAND.md#if-the-traces-are-small) if applicable
and include uncertainties in the source, transport, angles and clocks.
Run **python3 -IBS visitor.py** for constructed controls down to
$2^{-80}$. The bend integral uses monotone sums and outward rational
square root bounds. No measured OPH gravitational strength enters.
