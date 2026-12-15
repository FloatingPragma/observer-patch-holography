# A radial clock check on two grazing bearings

**Two local bearings can fit two different momentum conventions. A held difference of round trips on one clock can distinguish them.** On a static de Sitter control the difference of half times exceeds .00301. With the same bearings the shifted convention predicts less than .00226 on the specified short band, including any common turnaround delay. The Level 4 records supply local calibration. The bearings and reflected flights are predictions.

[Calculated comparisons](turn_delays.json) · [Replay](turn_delays.py) · [Interval checks](test_turn_delays.py) · [Two launch signs](../row_26/turn_pitch.md) · [Timing control on another guide](paired_returns.md)

## 2a · Which records to compare

Use the [charged guide](../row_30/README.md#the-comparison), Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Keep f=−1 and 0 separate. The [pitch records](../row_26/turn_pitch.json) give two preparations per field with \(\alpha=\omega/(kv)=15,3\) on the envelope branch. At 1239 five times the lower-rate gain from the first to second write measures v in cells per sweep. The [wave records](../row_30/waves.json) also supply a third pitch .4 and the local law
\[
 \cos\omega=c_0-p(1-\cos k),\qquad v=\omega'=p\sin k/\sin\omega .
\]
Here \(c_0\) comes from the zero-pitch return, p from the sharp transfer. The calculation tests the first two speeds against the measured currents on both signs. The third speed is a prediction of this dispersion.

**Proposed comparison.** Use both settings at the **same** observer X at independently surveyed areal r, on copies of the same source. The different radius labels used to tune the preparations specify pitches only. At tangency compare slopes \(L_i=d\theta_i/d\Phi\), with \(\theta\) measured from the outward radial direction. On held trials send tagged packets **radially** to the same outward stationary mirror and reflect them elastically. X records each send and matching receipt, including all waits, and takes half the elapsed time. Require identifiable paths, bounded pulse distortion, stable local units and measured or controlled latency. Use one branch for \(H=N\omega\). With the common offset in \(H_\sigma=U+\sigma N\omega\), average the two opposite phase preparations with outward group velocity separately for each pitch, for both the slopes and half times.

These are distinct measurements. The local experiment uses extended waves over five cells and reports no such trajectory. The [H–P pilot](paired_returns.md) resolves two tags on another source and demonstrates the effect of a wait. Its first arrivals do not measure these group delays.

## 2b · What must agree

Assume one static spherical geometry with proper outward distance x from X, \(dr/dx=\sqrt F>0\), lapse N, and the same isotropic dispersion in proper units throughout. Take X's proper time units. Put \(g=\log[N(x)/N(0)]\), \(\gamma=g'(0)\), and \(u=(U(x)-U(0))/N(0)\). The [grazing calculation](../row_26/turn_pitch.md#2b--what-the-opposite-phases-buy) requires
\[
 L_i=-\sqrt F+r\alpha_i\gamma,\qquad
 \gamma=(L_1-L_2)/(r(\alpha_1-\alpha_2)).
\]
The initial inward areal coefficient is \(D_{\rm full}=r^2\sqrt F\,\gamma\) for an initially stationary geodesic. One local measurement alone cannot establish an inverse square.

Let h be the mirror's proper distance. The local positive splitting on each leg is \(e_i(x)=(\omega_i-\sigma u)e^{-g}\) by stationarity. Use the smooth positive-speed branch, with no mode conversion. With half wait \(\tau\), X's half time is
\[
 T_{i,\sigma}=\tau+\int_0^h\frac{e^{-g(x)}}{v(k(e_i(x)))}\,dx.
\]
Unlike the angular coefficient, this integrand is unchanged by relabelling the momentum magnitude \(k\to\pi+k\) with the same frequency as a function of the old k. Define
\[
 b_i=\omega_i\omega_i''/v_i^2=\omega_i(\cot k_i/v_i-\cot\omega_i),\qquad W_i=v_i T_i .
\]
At X the scaled integrand starts at one with slope \((b_i-1)\gamma+\sigma b_i u'(0)/\omega_i\). The sign average cancels the offset derivative. Hence
\[
 W_i=h+(b_i-1)\gamma h^2/2+v_i\tau+O(h^3).
\]

* With turnaround removed, \(2(W_1-W_2)/[W_1W_2(b_1-b_2)]\to\gamma\). The mirror needs no clock and h need not be known. The two b values are approximately 14 and 2 on either field.
* For an unknown common additive wait invert the three columns \(1,b_i-1,v_i\) on W. If the first two answers are H and C then \(2C/H^2=\gamma+O(h)\). The third column absorbs the common wait exactly. A pitch-dependent delay of order \(h^2\) can imitate a slope. Timing errors and errors in the scaled speeds must resolve a second-order difference. These limits require a ray regime with packet scales small compared with h as the ratio to the curvature scale shrinks.

## A finite discriminator

Supply unit horizon length and common speed and clock calibration. For X at \(r=1/4\) on the de Sitter control, \(N/N_X=\cos x-\sin x/\sqrt{15}\), \(\gamma=-1/\sqrt{15}\), \(U=0\). Use \(h=.001\). The two envelope slopes are −1.936492 and −1.161895. The shifted momentum can reproduce both by changing the inferred \(\sqrt F\) and \(\gamma\).

| f | Shifted \(\sqrt F\) | Shifted \(\gamma\) | Half time difference \(T_1-T_2\) on the control | Three-pitch estimate |
|---|---:|---:|---:|---:|
| −1 | .30037 | −145.45 | .003019 | −.257350 |
| 0 | .31733 | −48.28 | .003019 | −.257344 |

Here the last two columns are computed independently of the angular inversion. An added common .0002 half wait drives the uncorrected two-pitch estimates below −6 and cancels in the difference and the three-pitch estimate. Reversing the sine term in the lapse reverses the recovered sign.

For an exclusion using **only two timed pitches**, use the very same two settings as the bearings. Allow the shifted fit the same r, \(L_1-L_2=-.7745967\pm.0021\), errors of \(10^{-8}\) in each k, p and \(c_0\), any \(0<h\le.0011\), \(|u|\le10^{-6}\), and \(|g'(x)-\gamma|\le.5\) relative to its **own** launch gradient. These are additional independent calibration and regularity requirements. The two fitted gradients including this drift lie in [−147,−144] and [−49,−47] respectively. On 64 radial bins multiply that interval by x to enclose g. Integrate upper bounds on the positive part of the difference of the two travel integrands to cover all such h. The [interval test](test_turn_delays.py) gives less than .00226. Integrating lower bounds on 32 bins at the nominal control gives more than .00301. Errors below .00037 per difference leave the ranges disjoint.

The finite test excludes that particular shifted fit under those bounds. A varying medium, a different momentum law, uncalibrated radii or uncontrolled time conversion can change the prediction. No source-induced delay or gravitational strength is measured here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.turn_delays"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_turn_delays"
~~~
