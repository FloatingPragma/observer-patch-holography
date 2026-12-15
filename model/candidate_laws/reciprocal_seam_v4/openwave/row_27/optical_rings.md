# A radial survey from one oblique track

**Only the two end radii need proper labels.** In a stationary spherical band a ray's incidence and azimuth give the optical radius and radial optical length all along the track. A second reading uses travelling cells and local clocks. Both supply the inputs to the [weighted release test](../row_26/turn_band.md). A new launch tests the predicted landing and delay.

[Synthetic records](optical_rings.json) · [Calculation](optical_rings.py) · [Independent checks](test_optical_rings.py) · [Earlier survey using interior radii](../row_26/angular_release.md)

## 2a · What the stations report

Inner and Outer hold independently identified areal radii \(u,v\) on the same blank and source trials. Inner launches an outward signal at a fixed nonzero sine s. On the route retain each station's incidence angle θ to the outward radial and its azimuth Φ in the shared plane. No clock or proper radial coordinate is requested at an intermediate station. Require identified direct crossings, calibrated directions, coverage, and missed and multiple hits accounted for. Use identical copies where detection is destructive.

**Hold out** a second sine \(s'<s\). Compare the actual landing azimuth and half the difference on Inner's clock between its round trip and a radial round trip. Require prompt retracing reflections or correct all delays. The excess cancels a common wait. Only differences on that one clock enter. This requires stable gain and the same stationary geometry throughout the comparison.

## 2b · The optical quantities in common units

Use the [band assumptions](../row_26/turn_band.md) with light speed one, radial proper length \(dr/f\), lapse N and a unit reference horizon. Set \(N(u)=q_u=\sqrt{1-u^2}\) separately on every arm by a constant change of time coordinate. Inner's proper intervals are \(q_u\) times the coordinate intervals. Define
\[
 R=r/N,\qquad d\chi=dr/(Nf),\qquad h=dR/d\chi .
\]
The optical metric in the ray plane is \(d\chi^2+R^2 d\Phi^2\). Conservation of angular momentum per energy and projection on the local directions give
\[
 b=su/q_u,\qquad R=b/\sin\theta,\qquad
 d\chi=R\cot\theta\,d\Phi,\qquad h=-d\theta/d\Phi .
\]
The last identity follows by differentiating the first two along the path. These equations apply at ordinary outward crossings \(0<\theta<\pi/2\). A survey of the profile as a function of R also needs a single monotone branch. The weighted integrals themselves need no numerical derivative. In particular \(\int d\chi/R=\int\cot\theta\,d\Phi\). Winding, orientation and launch sine must be measured consistently between trials.

**Independent cell comparison.** Use the [travelling cell convention](turn_clock.md) with length ℓ, proper period τ and local light speed β in cells per sweep, \(\beta\ell/\tau=1\). At each ring let \(H=r/\ell\), for example from an unwrapped tangential phase per radian divided by the local pitch. Require the momentum convention independently. Send two matched radial tags from Inner, measure spacing L there and M at reception in local sweep counts. Stationarity gives
\[
 P=M/L=\frac{N/\tau}{q_u/\tau_u},\quad
 \rho=\frac{H}{\beta P}=\frac{q_u}{\tau_u}R,\qquad
 R=\frac{u}{q_u}\frac{\rho}{\rho_u}.
\]
Arbitrary interior sweep factors cancel. With \(A=fr\partial_r\log H\ne0,\ B=fr\partial_r\log(N/\tau)\) from the [medium survey](../row_26/turn_medium.md),
\[
 d\chi=R\,d\log H/A,\qquad h=A-B-A\,d\log\beta/d\log H .
\]
Equivalently \(\log P=\int_u^r(B/A)d\log H\), leaving the pulse spacing as a separate check. If T is the corrected radial half trip in Inner's raw sweeps, then \(dT=\rho\,d\log H/A\) and \(\Delta\rho=\int h\,dT\). This tests the scale on each interval without a proper time assignment at its outer station. A common rescaling of the physical metric and both local units still preserves these readings.

## A finite prediction with a control

Let \(z=\sin\theta,\ k=s'/s,\ c=\sqrt{1-z^2},\ c'=\sqrt{1-k^2 z^2}\). The held ray has local sine kz on the corresponding ring. From the original track alone predict
\[
 \Phi'_{\rm end}=\int k\,c/c'\,d\Phi,\quad
 \chi_v-\chi_u=\int b\,c/z^2\,d\Phi,\quad
 \Delta T=\int \frac{b k^2 c}{c'(1+c')}\,d\Phi .
\]
Here ΔT is half the travel-time excess in **coordinate units**. The last formula integrates \(d\chi(1/c'-1)\) with subtraction inside the integral. Multiply by \(q_u\) for Inner's proper reading. The ratio to the radial half time removes even Inner's gain.

For controls set \(N=\sqrt{1-r^2}\), \(x=\operatorname{atanh}r-\operatorname{atanh}u\), \(w=x(v)\) and \(f=N/[1+a(2x/w-1)]\). The two signs of a have the same total radial time w, all stationary clock ratios and incidence at every areal radius. Their azimuth records differ. Launch with s=1/2 and reserve \(s'=1/3\).

| Band | a | Predicted landing in radians | Predicted ΔT | Direct landing and ΔT |
|---|---:|---:|---:|---:|
| .20–.25 | −.2 | .07242–.07254 | .002522–.002527 | .072481, .002525 |
| .20–.25 | +.2 | .07008–.07020 | .002439–.002444 | .070143, .002441 |
| .40–.50 | −.2 | .07752–.07766 | .005768–.005780 | .077589, .005774 |
| .40–.50 | +.2 | .07456–.07470 | .005543–.005555 | .074628, .005549 |

Use 65 ordered reports including endpoints. Allow \(10^{-5}\) absolute error per incidence sine and \(10^{-7}\) radians per azimuth, with exact launch and radii. Assume nonincreasing sine between reports. Bound z by the two uncertain endpoint values on each interval, evaluate numerator and denominator bounds separately, and widen each azimuth difference by twice its error. The table rounds the resulting sums outwards. Held errors below .001 radians and .000035 in the half-time excess still separate the cases. Sampling and alignment errors must fit the budget. The longest outbound survey is below .14 and the longest held round trip below .263. Both separately fit the [reference window](../row_26/prefix_test.md) of width .28 with negligible apparatus delay.

These examples use supplied metrics. The [Level 4 phase tags](turn_clock.md) give a detectable front and the [Level 202 echo](paired_returns.md) resolves an extra wait. Neither identifies a null path across the same two rims. No calibrated spherical bearings or physical source response have been supplied by those records. Optical data admit [pointwise alternatives](turn_clock.md#two-stationary-alternatives-with-the-same-recorded-clocks) even with both radii fixed. The band theorem concerns the specified weighted mean.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.optical_rings"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_optical_rings"
~~~
