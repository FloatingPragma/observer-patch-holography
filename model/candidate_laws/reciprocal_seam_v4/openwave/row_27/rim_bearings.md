# Can Inner keep the same two receivers?

**Yes. Adjusting the aim reverses the changes in the arrival bearings, yet
the predicted distortion and clock ratio keep the same first variations.**
This is a held test of the [two echo averages](../row_26/rim_echo.md) on
the compact pulse. The [ray calculation](test_rim_bearings.py) uses
supplied comparison metrics. No v4 bearing or clock response is asserted.

## 2a · Which angle is held?

Use stationary rims at matched areal radii u=1/4 and v=1/2. On the blank
Inner launches two outward signals at angles α₁, α₂ from radial with
sines 1/3 and 1/2. Outer₁ and Outer₂ receive at azimuths Φ₁=.17775519
and Φ₂=.27872492 radians from the emitter's axis. Record the arrival
angles βᵢ from outward radial. Require calibrated radial axes, common
azimuths and direct propagation without refraction. Keep misses.

* With fixed aim, find the new landings on a calibrated receiving array.
* With fixed homes, hold those two azimuths and adjust the aim on matched
  copies. Use the **actual** launch sines on each arm.

Repeat the second signal along the same route within each arm. Correct
service delays. Divide the arrival interval by the emission interval on
their respective proper clocks to obtain Z. Stable gains cancel from the
log change for the same two clocks. Cross-calibrate if receivers change.
With Inner's spacing .005√(1−u²), the [blank scheduling window](pulse_window.md)
allows sends at −.195 and −.190. The flights take .301666 and .312578
in that reference coordinate. Check the window again after any changes.

Use \(k=\sin\beta_2/\sin\alpha_2\), reserving the first bearing and the
timing for the independent checks \(k=\sin\beta_1/\sin\alpha_1=(u/v)Z\).
Take the [angular contrast](pencil_shape.md)
\[
 H=B_2-B_1,\qquad B_i=\log\tan(\Phi_i/2)+
 \operatorname{atanh}\frac{\cos\alpha_i}{\sqrt{1-k^2\sin^2\alpha_i}} .
\]

## 2b · What follows from the exact echo result?

On the same smooth connected stationary collar, require one metric for
the short returns, these oblique rays, proper clocks and free release.
With the two entropy signs and the exact echo inequalities, \(m=D=T\),
where \(T=E/(4\eta)\) is fixed independently. Put \(q^2=1-r^2\) and
\(C=1/(rq^2)\). The release identity gives
\[
 (\delta\log N)'=T/(r^2q^2)-2T/q^4=-TC',\qquad
 \delta F=-2T/r .
\]
Thus \(N/\sqrt F\) changes only by a common time unit. Continuity gives
the same ratio at the rims. To first order use \(F=1-r^2-2\mu/r\)
with \(\delta\mu=T\). The direct rays then predict
\[
 \delta\log Z=[C(u)-C(v)]T=1.6T,\qquad
 \delta H=.07041091067\ldots T .
\]
Indeed H is identically zero on the blank for **any** two nearby aims.
Its two partial derivatives in the launch angles, including the changes
of landing and bearing along the blank rays, therefore vanish. This
proves the same first variation for the fixed-home procedure. The
[finite mean error bound](../row_26/rim_error.md) alone does not establish
the full profile needed here.

| Changes per T in radians | α₁ | α₂ | Φ₁ | Φ₂ | β₁ | β₂ |
|---|---:|---:|---:|---:|---:|---:|
| Fixed aim | 0 | 0 | .76615 | 1.21864 | .24121 | .36707 |
| Fixed homes | −1.42817 | −2.15858 | 0 | 0 | −.36777 | −.49067 |

The check integrates the affine null equation
\(\ddot r=L^2(r-3\mu)/r^4\) with unit local launch frequency and
\(L=u\sin\alpha\). It solves for the aim independently on each fixed
route. At synthetic \(\mu=10^{-4}\), H is about \(7.04731\times10^{-6}\)
at fixed aim and \(7.04097\times10^{-6}\) at fixed homes. Changing
only the background curvature changes Z but leaves H zero in both tests.

For angle errors at most ε each, allow 20ε per H on the boxes
α₁∈[.33,.35], α₂∈[.52,.53], β₂∈[.22,.23], Φ₁∈[.17,.19], Φ₂∈[.27,.29].
Indeed k<.47, the two absolute Φ derivatives sum to less than 9.8,
the two aim derivatives at fixed k to less than 5.5, and each
\(|\partial_k B_i|<.65\) with total absolute k sensitivity below 3.1.
Thus ε=5×10⁻⁸ radians would cost at most 2×10⁻⁶ on the contrast between
arms. This allows measurement errors only, with all other calibrations
held exact.
