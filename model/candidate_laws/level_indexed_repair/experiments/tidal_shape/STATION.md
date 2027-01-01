# Two local shapes and one ray predict a third station's sky

**2a and 2b · Conditional comparison for OW-26 and OW-27.**
A and B watch small probe arrays change shape. They compare
directions on one oblique light track. On the [static spherical
band](BAND.md) these readings can replace both the optical
amplitudes and the radial span. No input duration, absolute
range or numerical launch speed enters. C lies between them.
Given C's local shape response alone, A predicts the bearing
C will report and the radar phase A will count on a return
from C.

Keep the hypotheses $H=e=0$ throughout the band, with the
notation of that calculation. They require independent checks.
Use $W(x)=1-2\mu/x-\lambda x^2>0$ for $x=R/R_A$ and
$N^2/N_A^2=W(x)/W(1)$. Take $\mu\ne0$, $\mu<1/3$.
The markers are at rest. For the free measurements use probes
instantaneously comoving with each marker.

## What the two shapes fix

Use one stationary radial pilot with the same conserved
frequency $N\omega$ at every station. Each station measures
the [shape response](README.md) $Y$ along that radial direction
in its own pilot phase, with [spin corrected](FIVE.md) or
excluded. A common multiplier of all lengths at one station
cancels even if it drifts. From the radial and transverse
tides in [the band identity](BAND.md),

$$
 (\omega R)^2Y/2=R^2(K_r-K_t)=J-H=j+e-H=3\mu/x .
$$

Thus one stationary shape suffices per marker on this branch.
If $|e|,|H|\le\epsilon$ then $J-H$ differs from $j$ by at
most $2\epsilon$. Also propagate the drift of $xj$ in BAND
before using the following exact ratios.

Let $r=R_B/R_A>1$ and $n=N_B/N_A$. Measure the angles from
the outward radial of an independent oblique light ray. Match
its direct outward branch at both ends. With
$\sigma=\sin\theta_B/\sin\theta_A$ the conserved angular
momentum and the common pilot give

$$
 \sigma=n/r,\qquad Y_B/Y_A=n^2/r^3,\qquad
 r=\sigma^2Y_A/Y_B,\qquad n=r\sigma .
$$

Here $0<\sigma<1$ since $W(x)/x^2$ decreases on this band.
The clock ratio predicts the spacing of two identified arrivals
in independently matched local units. Counting both spacings
in the transmitted pilot itself would cancel the effect.

## The same ray fixes the strength

Measure the azimuth swept by that ray in its orbital plane.
The common centre and azimuth registration are extra geometric
inputs. Put $q=\sin\theta_A$ with $0<q<1$. For each candidate
$\mu$, the two endpoint readings fix

$$
 w=W(1)=\frac{r^2-1-2\mu(r^2-1/r)}{r^2-n^2},
 \qquad \lambda=1-2\mu-w .
$$

Along the ray $\sin\theta=q\sqrt{W(x)/w}/x$ and
$d\varphi/dx=\tan\theta/(x\sqrt{W(x)})$. Set $z=1/x$.
The measured azimuth must satisfy

$$
 \Delta\varphi=\int_{1/r}^1
 \frac{dz}{\sqrt{(q^{-2}-1)w+1-z^2-2\mu(1-z^3)}} .
$$

The denominator decreases strictly as $\mu$ increases since
$w$ decreases. A resolved bracket therefore gives a unique
strength up to measurement error. On the synthetic $r=2$
example the two bearings and two shapes admit all three
$\mu=0.099,0.100,0.101$ with adjusted pilot and impact scale.
The azimuth enclosure $[0.171353,0.171484]$ radians selects
the middle one among these and bounds $\mu$ between the
other two.

**An alternative local reading.** Instead of this azimuth,
measure A's [light polygon turn](../cut_variance/nested_sources/annular_balance/motion_and_light/TWO_SPEEDS.md)
$P_A=(1-3\mu)/\sqrt w$ in the short-arc limit. With
$k=P_A^2/[3r(r^2-n^2)]$, the equation for $t=1-3\mu$ is

$$
 t^2=k[(r-1)^2(r+2)+2(r^3-1)t].
$$

It has exactly one positive root. Check $w>0$ and consistency
with the sign of $Y_A$. This version can reserve the azimuth.

## What A can withhold

The predicted squared phase scale at A is
$U^2=(\omega_A R_A)^2=6\mu/Y_A$. C reports just $Y_C$.
Solve $Y_C/Y_A=W(x)/(w x^3)$ for C's marker. The right
side decreases strictly since $W(x)/x^2$ is positive and
decreasing. With $n_C=\sqrt{W(x)/w}$ the predictions are

* C's reception interval relative to A's emission interval
  is $n_C$ on a stationary route. An outward oblique ray
  gives $\sin\theta_C/\sin\theta_A=n_C/x$.
* A's phase on a prompt radial round trip to C is
  $2U\sqrt w\int_1^x dy/W(y)$. This follows from the
  radial null equation. Withhold the entire echo. Bound
  turnaround and path delays separately.
* The initial release has
  $R_A d^2R/d\tau^2=-\mu/x^2+\lambda x$ on the probe's
  proper clock. A comparison in release phase units uses
  $\omega_C R_A=U/n_C$. Weighing the source and deriving
  its coupling to $\mu R_A$ remain separate requirements.

**Pilot control.** If the conserved frequency used at B is
a factor $a$ above A's, the inferred $r$ is multiplied by
$a^2$. A pilot reset can violate radius order. It can also
make a station at $7/4$ imitate the shape at $3/2$ while
giving a different light bearing. Require a matched wave
without resetting and bound any relative drift. Propagate
joint input intervals through the ratios and monotone
inversions. Weak shapes, nearly equal markers and $W$ near
zero can make the comparison unresolved.

Run **python3 -IBS station.py**. The [synthetic checks](station.py)
bound the finite azimuth with monotone sums in both variables.
The turn version checks three geometries at two pilot energies
and three intermediate radii. It brackets the squared echo phase
from independent midpoint sums in radius and inverse radius.
The stationary pilot, local shapes and angular comparisons have
yet to be established on the reference law.
