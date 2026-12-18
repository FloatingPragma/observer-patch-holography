# Which way would a released probe go?

**2b · The timing comparisons leave even the sign open.**
Fix the expanding reading of four settled Loom histories.
Observer 0 could release a test reflector at rest by radar.
Two descriptions give opposite changes of radar range
while preserving every comparison in the
[appointment test](IMPULSE.md). The release is a prediction.
These journals contain no identified free reflector.

[Clearance and optical calculation](impulse_radar.py) ·
[Numbers](impulse_radar.json) · [Independent integration](test_impulse.py)
· [Scalar bounds](Impulse.lean) · [Source and two rims](GRAVITY.md)

## Keep all the clocks

Use the [fractional placement](TRAVEL_CLOCK.md) with first
optical period one and ratio q = 0.999. Recenter the three
spatial coordinates on home 0. Keep the same contact
addresses, loop reports, electric records, hand trajectories
and calibrated signs. At fixed comoving position let one
period have proper duration one. On the first period optical
time is η and the observer's time is

\[
 t(η)=\frac{\log(1-(1-q)η)}{\log q},\qquad
 H=-\log q,\qquad a(η)=t'(η).
\]

The first description has metric
\(a^2(-dη^2+dr^2+r^2dΩ_2^2)\).
For a radial reflection at optical coordinates (η,r)
observer 0 records the emission and receipt times
\(t(η-r),t(η+r)\). Write T for their midpoint and R
for half their difference. In these coordinates the
radial metric is

\[
 \operatorname{sech}^2(HR)(-dT^2+dR^2).
\]

Indeed, substitute \(η\pm r=t^{-1}(T\pm R)\) in the
null differentials. The two endpoints give
\(\tanh(HR)=(1-q)r/(1-(1-q)η)\).
R is a radar distance. The area radius would instead
be \(\tanh(HR)/H\) in this first description.

Multiply the full four-dimensional metric by \(F^2\).
Use \(F=1+χ[\cosh^2(HR)-1]\), with a smooth cutoff
between zero and one. Let χ be one for
\(|η-0.5|\le0.005, r\le0.0025\) and zero outside
\(|η-0.5|<0.01, r<0.005\). A product of smooth
cutoffs of the two squared coordinates suffices.
The formula for the hyperbolic tangent makes F smooth
at the centre. F equals one with zero first derivatives
on observer 0. The central clock, light paths and all
causal comparisons survive. A positive conformal
rescaling preserves causal directions pointwise and the
unparametrized [null geodesics](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html).
The light received at the centre from the same specified
reflection event therefore has the same radar labels.

**Check every moving clock.** At η = 0.5 trace each of
the 320 strands to the nearer end in time of its current
leg. This stays in one straight half of the
[specified bend](TRAVEL_CLOCK.md). The hand moves a
distance 24/25 times that difference of optical times.
Subtract the endpoint's distance from home 0 and take
the absolute value. The reverse triangle inequality
gives a lower bound for *any* transverse direction.
Over the surrounding interval even a change of strand
at a meeting can decrease this bound by at most 0.0096.

| History | Other fixed sites | Hands at midpoint | Hands throughout |
| --- | ---: | ---: | ---: |
| L2-6093 | 0.018688 | 0.074881 | 0.065281 |
| L2-7093 | 0.041298 | 0.049872 | 0.040272 |
| L2-8093 | 0.054439 | 0.077805 | 0.068205 |
| L2-9093 | 0.126964 | 0.016271 | 0.006671 |

All entries are lower bounds in optical units. The
[integer check](impulse_radar.py) uses millionths and
subtracts a unit for the rounded distance. All exceed
the support radius. The other stationary clocks and
moving hands are unchanged, including their elapsed
times. Messages other than hands have only the causal
delivery constraints in this test. The material response
of a clock to tidal curvature is outside this model.

## An additional observer reading that differs

On the inner region the radial metric after the change
has factor \(\cosh^2(HR)\). For a radial metric
\(e^{2f(R)}(-dT^2+dR^2)\), the action for a freely
released massive probe has integrand
\(e^f\sqrt{1-\dot R^2}\). Differentiating with T as
clock gives \(\ddot R=-(1-\dot R^2)f'(R)\). Thus
the two predictions in **the same radar coordinates** are

\[
 \ddot R=\pm H\tanh(HR)(1-\dot R^2).
\]

Start at \(T=t(0.5)\), \(R=0.001\), \(\dot R=0\).
Ask for the next range after 0.0005 central periods.
Even light speed keeps R between 0.0005 and 0.0015.
The inverse clock has slope less than 1.002 on this
interval and its two radar endpoints, so all reflections
stay within the inner region. The sign holds throughout.

For a finite size bound take \(0.001 < H < 0.001002\).
The magnitude of the acceleration is below
\(1.51\times10^{-9}\). Hence speed stays below
\(10^{-12}\) and R between 0.000999 and 0.001001.
Using \(x-x^3/3\le\tanh x\le x\) for positive x
gives magnitude between \(0.99\times10^{-9}\)
and \(1.01\times10^{-9}\). Integration places
each absolute displacement between \(1.23\times10^{-16}\)
and \(1.27\times10^{-16}\). The predicted ranges
are separated by more than \(2.46\times10^{-16}\).

The [independent optical calculation](impulse_radar.py)
integrates the radial geodesic for \(\log(aF)\) and
recovers the radar times from the two null rays. It gives
changes of about **+1.25125 and −1.25125** in units of
\(10^{-16}\) periods with c = 1. The [other integration](test_impulse.py)
works directly with the small radial displacement on the
central clock. The [Lean checks](Impulse.lean) cover
the scalar sign, clearance and integrated gap implications.
The metric argument and integer inputs are separate.

## Which premise would decide this?

A specified source and field equation can constrain the
metric inside the small region. The second metric need
not obey the vacuum Einstein equation. Assuming that
equation there would remove this freedom by assumption.
The comparison shows what the *timing evidence* leaves
open under the stated detector and transport rules.
It gives no exclusion of a source theorem on Loom.

The [finite gravity argument](GRAVITY.md) would instead
use a measured source, two calibrated areas and the
corresponding radial clock comparison on one preparation.
It concerns a static first variation at fixed area radius.
The example here permits time dependence and matches
radar radius. Transferring that implication would require
the domain and radius conversion. No resolving readout
at the subperiod separation above is identified. A
complete implication from measurable premises could
decide a release even below direct resolution.
