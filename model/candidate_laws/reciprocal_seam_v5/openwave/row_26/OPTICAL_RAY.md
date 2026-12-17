# Three bearings test the sign of a compact mass

**OW-26 and OW-27 · 2b.** Three observers could distinguish the effect
of a compact source from uniform curvature using one outward light
ray. They would need neither distances nor clocks for this **sign**
test. Two successive marks on the same path also let them infer
relative radii and predict a fourth observer's readings. With the
[first azimuth gap](THREE_ARC.md) one can also allow a term linear in
radius and predict the second gap. A [radar alternative](RADAR.md)
uses one moving mirror.

**2a · What the observations supply.** On [World fork 204](RAY_TRANSPORT.md)
U can [identify launch statistics and offsets 0–7](ONE_HOME.md)
for repeated preparations without coherence between active and
blank sectors. A neighbouring pair of offsets can otherwise agree
exactly. The raw probe
signs fail a necessary directional test for the proposed family of
aims. The [local phase](../row_27/visit_phase.md) measures an active
turn. No three stations on this release have yet identified a common
oblique light ray, a centre, exterior vacuum and independently
calibrated proper intervals. The collinear placement of U,T,H,Y from
C in [the opening views](../row_27/probe_geometry.md) gives no such
triangle. All numerical examples below are mathematical controls.

[Lean proof](OpticalRay.lean) · [Calculation](optical_ray.py) ·
[Examples](optical_ray.json) · [Independent checks](test_optical_ray.py)

## One ray, three directions

Assume a static spherical vacuum with
$f(r)=1-2m/r-\Lambda r^2/3>0$ and
$ds^2=-f\,dt^2+dr^2/f+r^2d\Omega^2$, in units $c=1$.
Call the three stationary observers A, B and C here, independently of
the fork's abbreviations. Identify three successive crossings of one
outgoing, nonradial null arc. Each observer measures the direction of
propagation relative to the outward radial. Reverse the apparent
sightline at reception. Name this angle $\beta$ and put $w=\cos\beta$.
Independently register their **centred** azimuths $0,a,b$ in the orbital
plane with $0<a<b<\pi$. The two gaps between azimuths are additional
readings. Three inclinations alone would not suffice.

For impact $q>0$, conserved angular momentum divided by conserved
energy, $r\sin\beta=q\sqrt f$. This is the static local-angle formula
of [Ishihara et al., Eqs. 16 and 33](https://arxiv.org/pdf/1604.08308#page=5).
Writing $u=1/r$, differentiation along azimuth gives
$$
 u'=-w/q,\qquad w^2=1-q^2(u^2-2mu^3-\Lambda/3).
$$
On the outward interior $w>0$. Differentiate to obtain
$w'=q(u-3mu^2)$ and $w''+w=6muw$. Hence
$$
 \boxed{D=w_A\sin(b-a)+w_C\sin a-w_B\sin b=m K,\qquad K>0.}
$$
Indeed, solve the oscillator to each side of B. The unknown derivative
there cancels and the coefficient is
$$
 K=6\sin(b-a)\int_0^a\!\sin t\,u(t)w(t)\,dt
   +6\sin a\int_a^b\!\sin(b-t)\,u(t)w(t)\,dt .
$$
Lean `oscillator` and `harmonic` prove the sign from the first integrals
using differentiation and the mean value theorem. At zero mass $D$
vanishes for every allowed $\Lambda$. Its magnitude at nonzero mass
can still depend on the background. If inclinations have absolute errors
at most $e$ radians and each azimuth gap at most $h$, the error in $D$
is at most $3e+4h$ by the unit derivative bounds. A result inside this
allowance cannot establish the sign.

## What two successive marks add

Keep the emitter, stations, path and source fixed between the marks.
Measure their separations $t_i$ on each local clock. Propagation delays
cancel in these spacings. The instruments require a common calibration
of rates but no shared zero. Since $t_i=\sqrt{A f_i}$ with one common
$A>0$, the measured inverse range ratios are
$$
 x_i=r_0/r_i=(t_0/t_i)\sin\beta_i/\sin\beta_0 .
$$
This removes the assigned radii of the [earlier test](../row_27/three_clocks.md).
With $B=2Am/r_0$ and $C=A\Lambda r_0^2/3$, define
$$
 d_i=\frac{x_i^2 t_i^2-t_0^2}{x_i^2-1}
 = A-B z_i,\qquad z_i=x_i+1/(1+x_i).
$$
Two distinct $0<x_2<x_1<1$ determine the line and
$C=A-B-t_0^2$. The sign of $d_2-d_1$ must agree with the optical sign.
A fourth observation must lie on this line. Lean `radiusRatio`,
`fromLapse`, `recover`, `unique`, `massSign` and `fourth` give the
finite identities. Near-coincident radii or nearly radial rays make
this inversion poorly conditioned. Carry the instrument errors through
the ratios before claiming any value.

## Predict a fourth encounter before reading it

Within this family the three sets of readings give
$m/r_0=B/(2A)$, $\Lambda r_0^2=3C/A$ and
$Q=q/r_0=\sin\beta_0/\sqrt{f_0}$. To test the family, fix a fourth
azimuth independently. Withhold its inclination, pulse spacing and
echo. Integrate $x'=-w/Q$ and $w'=Q(x-3(m/r_0)x^2)$ from the first
station to that azimuth. At the new crossing predict
$\arccos w$, $\sqrt{A f}$ and the round trip on the first clock
for an immediate return along the same path,
$$
 \tau_{\rm echo}/r_0=2\sqrt{f_0}\int\frac{d\phi}{Qx^2 f}.
$$
A calibrated echo at an earlier station can supply the length scale
within the assumed family. Keep the fourth return independent.

In the [synthetic controls](optical_ray.json), radial quadrature
generates crossings at $x=1,.8,.6,.5$ with $Q=.93$, $\sqrt A=2.25$.
The forecast uses the fourth azimuth alone from that station. The
[checks](test_optical_ray.py) compare the two integrations.

| $m/r_0$ | $\Lambda r_0^2/3$ | $D$ | Largest absolute fourth error in the chosen units |
|---:|---:|---:|---:|
| 0 | 0 or .04 | within numerical precision of zero | below $10^{-10}$ |
| .06 | 0 | .003973 | below $10^{-10}$ |
| .06 | .04 | .003682 | below $10^{-10}$ |
| −.02 | .04 | −.001544 | below $10^{-10}$ |

**A shape that fools one comparison.** Add $-2h r$ to $f$ with
$h r_0=.03$, $m=0$ and $\Lambda r_0^2/3=.04$. This changes $w'$ by
a constant $-qh$, which disappears on differentiation. The harmonic
comparison still gives zero. Fitting the three spacings and directions
as a vacuum gives a spurious $m/r_0$ near −.01728. The two tests already
disagree at **three** stations. At the fourth the absolute errors are
.0302 radians, .0373 clock units and .192 echo units with supplied
$r_0=1$. Inferring the length from the first nonzero echo instead
leaves a .1524 error in the fourth return. A distributed source can require another
exterior model. These tests do not select an OW-19 profile.

## What would close the implication?

Given the metric above, a freely released radial probe initially at
rest has $d^2r/d\tau^2=-f'(r)/2=-m/r^2+\Lambda r/3$. Subtract the
matched vacuum contribution and the residual has the inverse-square
form. To predict its strength independently, the source comparison
on these same records must imply $m=G_N E/c^4$, with the coupling,
energy and length calibration fixed before using the exterior data.
A fit of $m$ to those data cannot supply this step. The optical
test also requires evidence that the signals are light, the stations
share the specified exterior and the measured intervals track proper
time. No claim of a measured attraction, cosmic expansion or physical
light delay follows from the synthetic controls.

From the repository root run
`python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_26.optical_ray`.
The Lean file covers the sign and finite inversion. The metric,
geodesic identification, calibrated observers and error model are
hypotheses of the physical application.
