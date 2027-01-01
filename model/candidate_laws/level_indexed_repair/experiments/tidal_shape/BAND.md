# Two optical readings and a span predict a release

**2a and 2b · Conditional comparison for OW-26 and OW-27.**
Stations A and B measure how neighbouring light rays would
separate, using [local probe shapes](OPTICS.md). On a static
spherical band with vanishing optical traces, two such readings
and one dimensionless radial span predict the initial fall of
a free probe, the ratio of pulse spacings and a light bearing.
The span matters. Two descriptions with identical optical tides
can give opposite signs for the release.

## What the stations compare

Use a common static spherical description with local light speed
one. Write $s$ for proper distance outwards, $R$ for areal radius
and $N$ for relative rates of stationary clocks. Put

$$
 F=dR/ds>0,\quad d\eta=ds/R,\quad
 A_N=d\log N/d\eta,\quad P=F-A_N .
$$

Dots below denote derivatives in $\eta$. The markers are at
rest in this description. Use observers instantaneously comoving
with them for the free-probe measurements.

Each marker measures $\omega R$ from the phase of a short
prompt tangential round trip divided by twice the azimuth
increment. Here $\omega$ is the local pilot frequency. A short
radial round trip measured at the same station gives $d\eta$
by dividing half its phase by $\omega R$. Sum these increments
between the markers for the span $L$. This uses local ratios.
It requires measured azimuths, matched shells, direct light,
controlled turnaround delays and bounds on finite steps and
phase drift. No synchronization between stations enters.

Multiply [the optical matrix](OPTICS.md) by $(\omega R)^2$
with the corresponding pilot in each direction. For a radial
ray call either screen diagonal $H$. For a tangential ray call
the perpendicular tangential entry $-j$ and the radial entry
$J$. The traces are $2H$ and $e=J-j$. The two endpoint readings
are $j_A,j_B$. The vanishing or small **traces throughout the
band** are separate hypotheses. Endpoint data cannot establish
them.

## How the span fixes the missing scalar

In an orthonormal frame the radial and tangential free tides
times $R^2$ are $-\dot A_N+A_N F-A_N^2$ and $-A_N F$.
The radial and tangential spatial sectional curvatures times
$R^2$ are $-\dot F$ and $1-F^2$. These follow by differentiating
$N$ and $R$ in $-N^2dt^2+ds^2+R^2d\Omega^2$. The static mixed
terms vanish. Subtract the spatial curvature from the tide as
in the null comparison. This gives

$$
 H=\dot F-A_N F,\qquad 1-j=FP,\qquad
 J=H-\dot A_N+2A_N F-A_N^2.
$$

Set $r=R/R_A$. Differentiating $FP$ gives $HP+JF$. Hence

$$
 \frac{d(rj)}{d\eta}=-r(eF+HP),\qquad
 \frac{d}{d\eta}\log(F/N)=H/F,\qquad
 \frac{dF^2}{d\log r}=2(F^2-1+j+H).
$$

When $H=e=0$ and $j_B\ne0$, the first identity fixes
$r_B=j_A/j_B>1$. The others give $N/N_A=F/F_A$ and

$$
 F^2=W(r)=1-2\mu/r-\lambda r^2,\qquad \mu=j_A/3 .
$$

The scalar $\lambda$ is dimensionless. Measure it by solving

$$
 L=\int_1^{r_B}\frac{dr}{r\sqrt{W(r)}} .
$$

The integral increases strictly with $\lambda$ wherever $W>0$.
There is at most one solution. A third marker must give the same
scalar with A. If $j_A=j_B=0$ the optical ratio supplies no
radius ratio. An independent marker comparison is then needed.

## Three withheld readings

* **Release.** At rest relative to a marker the radial geodesic
  has $d^2s/d\tau^2=-A_N/R$. With $\tau$ the released probe's
  proper time, the markers infer
  $R_A d^2R/d\tau^2=-FA_N/r=-\mu/r^2+\lambda r$ initially.
  This uses change in areal radius. Distinguish it from change
  in proper range. Local echoes give the required unit
  $\omega R_A=(\omega R)/r$ at release.
* **Clock comparison.** For two identified light pulses on the
  same stationary route, matched clock units and equal processing
  delays, B's reception interval divided by A's emission interval
  is $n=\sqrt{W(r_B)/W(1)}$.
* **Light bearing.** On an identified direct oblique ray with
  angle from the outward radial, $R\sin\theta/N$ is conserved.
  Predict $\sin\theta_B/\sin\theta_A=n/r_B$ and check the
  outward branch. This tests an endpoint bearing. An absolute
  flight time or a full image needs additional path information.

The inverse-square coefficient is read from optical distortion.
A gravitational strength prediction requires an independently
weighed source and an unfitted relation to $\mu R_A$. These
calculations supply neither. The reference law also needs the
free-probe, phase, angular and span measurements on that source.

## If the traces are small

Assume $|H|,|e|\le\epsilon$, $0<f\le F\le M$, $|P|\le B_0$
and $r\le r_{\max}$ throughout. Define
$D=Lr_{\max}(M+B_0)\epsilon$. Integrating the first two
identities gives

$$
 |rj-j_A|\le D,\qquad
 |\log[(F/F_A)/(N/N_A)]|\le L\epsilon/f .
$$

With $\lambda=1-2\mu-F_A^2$, integrate the derivative of
$(F^2-W)/r^2$ in $\log r$ from 1. Then

$$
 |F^2-W|\le E(r)=(r^2-1)(D+\epsilon).
$$

The release error is bounded by $(E+D/r)/r$ before instrument
errors. Enclose $r_B$ using the first bound. Bracket the span
using $W\pm E$ with positive lower bounds. Keep every compatible
scalar and propagate the clock bound to the bearing. Include
the observational intervals in these comparisons. A weak or
unresolved $j_B$ can make the radius test inconclusive.

## Controls

Run **python3 -IBS band.py**. The [synthetic tests](band.py)
generate the span independently in $z=1/r$ and invert it in $r$.
The test domain is $1<r_B\le 2$, $|\mu|\le1/10$ and
$|\lambda|\le1/16$. Both integrals use rational midpoint
bounds. For integrand $g$
and step $h$ the error is at most interval length times
$h^2\sup|g''|/24$, plus outward square-root rounding.
For $j_A=3/10$, $j_B=3/20$ the spans separate these rivals.

| Enclosed $\lambda$ | Squared pulse ratio | Squared sine ratio | Release |
|---|---:|---:|---:|
| $[-0.000004,0.000004]$ | $9/8$ | $9/32$ | $-1/40$ |
| $[0.039999,0.040001]$ | $37/38$ | $37/152$ | $11/200$ |

The replay also checks negative $\lambda$, reversed optical
sign, missing radius information and an incompatible span in
the stated control domain. Four perturbations with nonzero traces
test the error bounds at seventeen markers each.
