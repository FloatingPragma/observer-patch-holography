# One landing and one weighted volume per band

**A single fixed launch angle suffices to predict a positive-weight mean of
the release response.** The two inputs are a change of landing azimuth and
a change of the radial distribution of proper volume. A beam-width limit,
clock comparison and pointwise gravitational profile are unnecessary for
this mean.

[Two launch angles](radial_beam.md) · [Independent checks](test_band_optics.py) · [Optical balance and registration](optical_balance.md) · [One track with interior relays](angular_release.md)

## 2b · What Inner and Outer would compare

Keep the static spherical band, matched areal radii \(0<u<v<1\), compact source with
stationary exterior, common metric for light and free probes and all calibrations
of [optical balance](optical_balance.md#2b--from-a-spatial-profile-to-a-release).
Write \(q^2=1-r^2,\ n=δ\log N,\ m=-rδF/2\) and
\(D=-r^2δ(d^2r/dτ^2)=r^2q^2 n'+2r^2m/q^2\) on the released probe's proper clock.
The drive derivative holds r fixed. Throughout, a weighted spatial moment
of m means a measured change of proper shell volume, using
\[
 m\,dr=\frac{q^3}{4πr}\,d(δV).
\]
An independently calibrated proper-volume sample marked by radius can
supply such an integral by summing its indicated weights. Normalized
frequencies alone lack the total volume. The required band registration
and physical readings on the same v4 source remain open.

Inner shoots outward with fixed local sine 1/2. Outer records the azimuth Φ
swept to the landing in a common plane, including its reference direction.
Use repeated copies and calibrate misses. Set \(b=u/(2q_u)\) on the blank,
\(c=\sqrt{1-b^2q^2/r^2}\) and
\[
 G(r)=\int_r^v\frac{dx}{x^2 c(x)^3}
 =\frac{1/(rc)-1/(v c_v)}{1+b^2},\qquad g=G/(r^2q^2).
\]
Then, with all integrals from u to v,
\[
 \boxed{\int gD\,dr=\frac{δΦ}{b}+
 \int\left(\frac{2G}{q^4}-\frac{1}{r^3 q^2 c}\right)m\,dr.}
\]

Indeed the impact parameter \(b_t\) is proportional to \(1/N(u)\) at fixed
launch sine. Differentiate the null path
\(Φ'=b_t N/(r^2\sqrt F\sqrt{1-b_t^2N^2/r^2})\) with no turning point.
This gives
\[
 δΦ/b=\int[(n-n_u)/(r^2c^3)+m/(r^3q^2c)]\,dr .
\]
The first term integrates to \(\int G n'\,dr\), proving the formula.
A constant change of time unit cancels. The two scalar errors on the right
add in absolute value, the angular one divided by b. Include uncertainty
in launch, radii and weights separately.

Divide by \(\int g\,dr>0\) to test the independent prediction \(M=E/(4η)\)
on each band. Equivalently the inward acceleration averaged with weight
\(G/q^2\) is predicted to be \(M\int g\,dr/\int (G/q^2)\,dr\).
Doubling both radii changes these weights. A second launch sine changes
the averaging rule and must predict the same M under inverse square.

## A uniform average and an exceptional radius

Alternatively measure the [local shear](optical_balance.md#two-comparisons-independent-of-a-release)
H and one relative rate \(z=n(v)-n(u)\). Write \(y=1/q\). With **no**
source value subtracted, the [optical identities](test_optical_identity.py) are
\[
 U=qD/r^3+(1-2r^2)m/(r^3 q),\quad
 U'=-6qH/r-m/(r^2q^3),\quad n'=y'U-m/(r^2q^4).
\]
The primitive \(W=(q_u-q)(q-q_v)/q\) vanishes at both ends and
\(W'=r/q-q_u q_v y'\). Integrating \(W'U\) by parts gives
\[
 \int D\,dr/r^2=q_u q_v z+
 6\int(q_u-q)(q-q_v)H\,dr/r+
 \int(q_u+q_v-2q^3)m\,dr/(r^2q^3).
\]
Divide by v−u. The predicted mean inward change is \(M/(uv)\). These
are finitely many moments of the interior, requiring coverage. Agreement
on two bands alone cannot certify the pointwise law.

One point can also be recovered exactly. At x between the rims let w be
\(y_u\) below x and \(y_v\) above. Integrate \((yU)'=n'-6H/r\) and use
the equation for U′ on either side. Then
\[
 (y_v-y_u)U(x)=z+6\int(wq-1)H\,dr/r+\int w m\,dr/(r^2q^3).
\]
At \(x=1/\sqrt2\), \(D(x)=U(x)/2\). Elsewhere D still requires the
local term \(-(1-2x^2)m(x)/q_x^2\) as well as \(x^3 U(x)/q_x\).

**Why two arbitrary point values cannot follow.** A conformal rescaling
of spacetime by \((1+t f)^2\), restoring the areal coordinate, has H=0,
\(n=f/q^2,\ m=-r^3 f-r^2q^2 f',\ D=r^2[(1-2r^2)f'+2rf]\).
Take smooth bumps \(f=ε ψ((r-x)/ε)\) with ψ compactly supported,
ψ(0)=0 and ψ′(0)=1. Every finite set of stationary endpoint rates is
unchanged for sufficiently small ε, even if x is included. So are the
landing angles, since conformal rescaling preserves null paths and the
rims have not moved. Every fixed
integrable weighted moment of m tends to zero, while D(x) stays nonzero
away from the exceptional radius. If D(x) were determined on the full
space of smooth variations by finitely many such linear data, it would factor
linearly through their finite-dimensional image and hence continuously.
This contradiction also allows all H readings. A local measurement or
a further profile restriction can escape the obstruction.

[Tests](test_band_optics.py) compare both routes with direct geodesic
release under inverse square, independent oscillating profiles and a
clock rescaling. They also check the conformal control and the small-impact
beam kernel \(6(r-u)(v-r)/[(v-u)r^2]\) multiplying H against the plane
and transverse angular spreads. Their ratio is
\(\cos θ_u\cos θ_v\, b\partial_bΦ/\sin Φ\) from varying launch
inclination and rotating the ray plane. The check compares the b²
coefficient of its log change with the kernel integral. These are
analytic instrument controls.
