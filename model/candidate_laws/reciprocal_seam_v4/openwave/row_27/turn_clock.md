# Which clock would fix the missing length?

**A common light speed would let four charged bearings predict a light bearing despite changes of the cell and sweep units.** Even perfect agreement can leave different predictions for free fall at both tested radii. One further local length comparison would distinguish them.

[Replay](turn_clock.py) · [Rates](turn_clock.json) · [Independent checks](test_turn_clock.py) · [Medium inversion](../row_26/turn_medium.md) · [Single-clock delays](turn_delays.md)

## 2a · A signal front on the same charged guide

Use the [Level 4 registration](../row_30/README.md#the-comparison), release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. These are simulated follow-ups. Keep each electric exterior separately. Use the five cells (1207,1204), (1192,1236), (1239,1238), (1244,1247), (1245,1237).

Supply a single lower on the central cell with amplitudes \((1,\pm i)/\sqrt2\) and matching flux in each alternative. Both settings have the same initial placement probabilities. Keep the five cells in the actual alternating contacts. Each listener counts continuing writes including waits, aligned by contact reports from release. On fresh copies ask for the lower at stops 1 through 4. Count all attempts and subtract the minus rate from the plus rate.

| Listeners left and right | First nonzero write | Absolute difference on both fields |
|---|---:|---:|
| 1236 and 1244 | 2 | >.498 |
| 1204 and 1245 | 4 | >.1245 |

Left gives a negative sign, right positive. At the first turn the two central outputs have opposite contrasts. On the earliest path each subsequent visit must transfer the lower, multiplying its probability by the sharp transfer p. With \(a=\pi/4,\ h^2=a^2+[(6f_{\rm field}+9)/216]^2\) the [contact matrix](../row_26/test_turn_pitch.py) gives magnitude \(a\sin(2h)p^{n-1}/h\) at write n. A threshold .05 works with absolute errors below .02 per rate. Replacing the initial superposition by its placement mixture erases both signals.

The front advances **one cell per two-write sweep** on these two comparisons. This gives a candidate speed \(\beta=1\) in local units. It differs from every group speed on the measured band. In the [dispersion](../row_26/turn_pitch.md) put \(z=1-\cos k\). Then
\[
 \sin^2\omega-p\sin^2 k =
 p(1-p)\left(z-\frac{1-c_0}{1-p}\right)^2+
 \frac{(1-c_0)(1+c_0-2p)}{1-p}\ge0.
\]
Thus \(|v|\le\sqrt p<.708\) here. A resolved precursor on this guide does not establish an isotropic null cone. The test identifies neither flight in other directions nor a common speed standard between regions.

## 2b · What an independently calibrated null speed buys

Assume a stationary spherical patch with lapse N, areal radius r and radial proper element \(dr/f\), \(f>0\). Write \(\ell,\tau\) for the proper length per cell and proper time per sweep. Put \(\partial=fr\,d/dr\). The [four bearings](../row_26/turn_medium.md) after removing local medium gradients give
\[
 A=\partial\log(r/\ell),\qquad B=\partial\log(N/\tau).
\]
If the same light cone has constant physical speed \(\beta\ell/\tau\), a held tangential light ray must give
\[
 L_{\rm null}=-f+\partial\log N=B-A+\partial\log\beta.
\]
For constant β this is simply B−A. At a fixed physical radius \(1/\sqrt2\) on a unit de Sitter blank the [matched slope identity](../row_26/turn_slope.md) then gives \(\delta D=\delta L_{\rm null}/2\). At general radii the geodesic release requires \(D_{\rm full}=rf(f+L_{\rm null})\).

**One sufficient extra reading.** On any of the same isotropic trajectories \(dr/d\Phi=rf\cot\theta\). A second derivative of the independently surveyed areal radius at tangency gives \(r''/r=-fL_i\) for the measured bearing slope \(L_i\ne0\). This uses the [local arc test](../row_26/crossing_rays.md) and needs no identification of that dispersive ray as null. Equivalently a proper shell survey gives \(f=4\pi r^2\,dr/dV\).

Alternatively compare \(H=r/\ell\) across neighbouring rings, for example by calibrated unwrapped tangential phase per radian divided by k. Assume \(A\ne0\). An independent rotor with the same **proper** frequency at each ring would give \(s=d\log\tau/d\log H\) from phase per sweep. With \(b=d\log\beta/d\log H\),
\[
 f=A(1+s-b),\qquad D_{\rm full}=rf(B+As).
\]
This still requires an areal unit at the event. A common transmitted stationary frequency instead advances in proportion to \(\tau/N\) per sweep, duplicating B. The [second standard](weak_area.md#what-a-second-standard-would-fix) remains open.

## Two stationary alternatives with the same recorded clocks

Multiply the metric by \(C^2\) and both units by C, where \(C(r)>0\) and \(1+rC'/C>0\). The new radius is \(Cr\), the new lapse \(CN\), and the new radial gain \(f(1+rC'/C)\). In the old coordinates both \(N/\tau\) and
\[
 k=\ell\sqrt{f^2p_r^2+j^2/r^2}
\]
are unchanged, since the proper inverse spatial metric scales by \(C^{-2}\). Thus the whole ray Hamiltonian \((N/\tau)\omega(k;r)+U\) stays unchanged for fixed dimensionless dispersion and coordinate offset. This preserves paths, phases, bearings, null travel times and local counts \(Ndt/\tau\). Even a moving clock ticking once per local \(\tau\) has the same integrated proper time divided locally by that unit along the same path. An independently transported proper standard or a body known to be geodesic need not share this invariance.

Start with unit de Sitter. Put \(u=4r-1\), \(C=\exp(t\varphi)\) on \([1/4,1/2]\), where
\[
 \varphi=\tfrac14 u(1-u)[128(1-u)/7-8u].
\]
At both endpoints \(C=1\) for every t. Even the two areal radii and proper endpoint clocks agree. For \(|t|\le1/128\) the new radius increases throughout the band since \(|\varphi'|\le128/7+46/7\). At each endpoint \(w=tr\varphi'=t/[r(1-2r^2)]\), so
\[
 \bar D_{\rm full}=r(1+w)[-r^2+(1-r^2)w],
 \qquad \delta\bar D=1 .
\]
The symmetric quotient is exact. The unchanged geometry gives zero. These are **synthetic alternatives** with identical optical and cell observations, even at both ends of the same band. The example shows why a clock carried in the same drifting units cannot by itself select an inverse-square response. It supplies no gravitational coupling or observed change in free fall.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.turn_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_turn_clock"
~~~
