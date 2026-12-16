# Three signals and a check on both clocks

**Inner and Outer can recover the two spherical response coefficients from six local marks.** No shared time origin or prompt reply is needed. A change in clock rates can imitate both coefficients. A single oblique path with independently calibrated bearings detects that ambiguity. Under the same restricted geometry its two bearings alone predict the result of the clock experiment.

| Evidence | What changes when the source changes? |
|---|---|
| [Registered H and P contact](port_tags.md) | The electric reading changes. The three signed arrivals still take two local writes apiece after the charges stop. |
| [Signed field source at C](sky_clock.md) | Two translated launches have energy ratio 17/15. The [bare guide return](paired_tide.md) is identical at the first appointment. |
| [Supplied spherical geometry](crossed_tags.json) | The six marks recover both response coefficients. [Two bearings](tag_bearing.json) distinguish the same apparent result caused by clock drift. |

The three lines use different preparations. **The missing observation is propagation or its finite implication on the weighed source**, with the same event, clock and areal calibrations. The registered contact has no established identification with Inner and Outer. The latest [clock alignments](../../research/observer_clock/light_alignment/README.md) fix relative clock strides within each tested receiving group. The [two boundary receivers](../../research/paired_ends/paid/sheets/README.md) can infer a rest price on another preparation with the work meter attached to the specified clocks. Neither transfers a proper interval or a source strength to these two rims.

## 2a · Six marks in the available window

X at Inner emits two distinct tags and identifies the incoming one. Y at Outer sends its own tag without waiting for X and identifies both incoming tags. Keep the local records including waits. Measure or bound emission and detection latencies. Use repeated matched copies if needed, with registered origins **within each station** across those copies. Write a,b,c for X's two sends and one receipt, d,e,f for Y's send and two receipts. Form
\[
 k=(f-e)/(b-a), \qquad H=\tfrac12[c-a+(e-d)/k].
\]
If the two forward delays agree and the clocks have arbitrary origins and constant rates x,y in a common stationary chart, k=y/x. H is x times the mean of the forward and reverse delays. The two launch times cancel. [Lean checks the elimination](CrossedTags.lean). Two tags in just one direction leave the delay mixed with the clock offsets. One in each direction leaves the rate ratio free. Three suffice in this affine comparison without external synchronization.

Use [the compact pulse window](../row_27/pulse_window.md) with \(u=1/4,v=1/2\). In the unit de Sitter reference the radial time is \(D_0=\operatorname{atanh}v-\operatorname{atanh}u=.29389333\). Put the three sends at −.168, −.166 and −.167 in the **reference calculation**. All arrivals precede .129 for the tested small perturbations. The guarded clock bins of the N=960 wide, narrow, earlier and later releases stay inside every enclosing aperture along the paths. A sequential return would take .58779, longer than the interval −.20 to .13. This schedule establishes feasibility in the supplied geometry. Its coordinate values are absent from the decoder.

## 2b · What would prove the release prediction

Assume a smooth stationary spherical shell with the [two constant responses](sky_clock.md#2b--shortest-conditional-bridge-to-gravity-on-this-family), independently surveyed radii, direct reciprocal null propagation and stable conversions from written records to local proper intervals. The lapse N and inverse radial metric F through first order in drive t have
\[
 h=1-r^2,\qquad N^2=h-2tA/r,\qquad F=h-2tM/r,\qquad M=B+(A-B)r^2.
\]
A common lapse normalization cancels. The profile with constant A,B is a substantial hypothesis. For arbitrary radial functions use the [band comparison](band_clocks.md). Define \(z=\delta\log k,\ b_H=D_0\delta\log H\). Since \(k\propto N(v)/N(u)\) and \(H\propto N(u)\int_u^v dr/(N\sqrt F)\),
\[
 z=8A/5,\qquad
 b_H=\int_u^v \left[\frac{A+M}{rh^2}-\frac{A}{u h(u)h}\right]dr
      =J(A+B)+C A,
\]
\[
 J=\log\frac{v\sqrt{h(u)}}{u\sqrt{h(v)}}=.80471896,\qquad
 C=1/h(v)-1/h(u)-D_0/(u h(u))=-.98727822 .
\]
Thus \(A=5z/8,\ B=(b_H-CA)/J-A\). The [sixteen-contact timing test](front_average.md) alone measures only A+B. In particular the fixed linear projection would force \(b_H-5Cz/8=0\) on this class if it really gave the physical light fronts.

With \(\mu=E/(4\eta)>0\) from the [independently calibrated source and entropy balance](shell_readout.md), the shortest clock criterion here is
\[
 \boxed{z=1.6\mu,\qquad b_H=.622159693976\ldots\,\mu .}
\]
Use the exact factors above. [CrossedTags.common_iff and release](CrossedTags.lean) show this is equivalent to \(A=B=\mu\), giving \(M=\mu\) and \(-r^2\delta\ddot r=A+2(B-A)r^2=\mu\) everywhere on the band for [geodesic release at full rest](rest_launch.md). Doubling r quarters the additional inward acceleration. If an [independent volume survey](front_average.md) already fixes the weighted mean of A,B to μ, the first comparison z alone suffices. This is a first-order statement about a specified source and domain. No inverse-square strength is fitted to travel or release.

| Pulse at N=960 | E | Predicted η z | Predicted η b_H |
|---|---:|---:|---:|
| Wide | 13.81219 | 5.52488 | 2.14835 |
| Narrow | 25.56284 | 10.22514 | 3.97604 |
| Earlier | 12.94893 | 5.17957 | 2.01408 |
| Later | 14.67546 | 5.87018 | 2.28262 |

These targets use the [weighted sign energies](sky_tensor.md) with the same constant power bins. The ratios are independent of η. Absolute strength still needs its [independent calibration](shell_scale.md). With error bounds \(e_z,e_b\) at fixed calibrated radii, \(e_A=5e_z/8,\ e_B=(e_b+|J+C|e_A)/J\) suffice. The release uncertainty is at most \((1-2r^2)e_A+2r^2 e_B\). Include source, gain, finite-drive and geometric uncertainties separately. Discrete marks alone cannot certify arbitrary resolution.

## One oblique signal can reject a false positive

If X and Y acquire log-rate drifts \(d_X,d_Y\) per unit drive, measured z gains \(d_Y-d_X\) and \(b_H\) gains \(D_0d_X\). The [clock control](test_crossed_tags.py) keeps the entire geometry fixed and chooses drifts 2.11696 and 3.71696. The six marks then imitate **A=B=1** to first order.

Use the same two areal rims and an off-axis receiver on Outer. Assume the response is spherically symmetric through the entire angular comparison. Match its azimuth relative to Inner across copies. On the blank send a direct ray with launch sine 1/4 and measure the arrival direction relative to outward radial. The blank incidence sine is .11180340, the predicted azimuth is .131412 radians and the travel time .298172. Sending at −.1684 fits even the translated apertures for sufficiently small changes. The oblique shooting checks use \(t=\pm10^{-5}\) and arrive before .130. The radial checks extend to \(|t|=1/4096\). Aim on repeated matched preparations and retain misses. Define p as the log slope of the launch sine needed to reach the same receiver, and \(z_\theta\) as the arrival log-sine slope minus p. Conservation of angular momentum divided by frequency gives \(z_\theta=8A/5\), independently of clock drift.

To check the second combination, let \(\ell=u\sin\alpha/N(u)\) be the impact parameter. Fix the angular integral
\[
 \Phi=\int_u^v\frac{\ell N}{r^2\sqrt F\sqrt{1-\ell^2 N^2/r^2}}\,dr .
\]
On the blank put \(P=1-\ell^2h/r^2,\ f=\ell/(r^2\sqrt P),\ g=1/(rh),\ W=\int f/P\,dr\). Differentiating at fixed Φ gives \(p=-c_1 A-c_2 B\), where
\[
 c_1=\frac1W\int f\left[\frac{g(u)-g(r)}P+\frac r h\right]dr=1.24112334,\quad
 c_2=\frac1W\int f/r\,dr=2.89902370>0 .
\]
So the two local bearings predict \(p=-4.14014704\mu\) and \(p+z_\theta=-2.54014704\mu\) on the equal response. Both are zero on the clock imitation. [The algebra](TagBearing.lean) recovers both responses and then both drifts. With errors \(e_p,e_\theta\) on \(p,z_\theta\) respectively, the error in B is bounded by \((e_p+5c_1e_\theta/8)/c_2\) at fixed design. If the azimuth changes by \(\delta\Phi\), B is biased by \(-\delta\Phi/(Wc_2)\). [Independent geodesic shooting](test_tag_bearing.py) reproduces the prediction and makes an otherwise empty reference look like B=−1 by moving the receiver. Station keeping, local axes, absence of refraction and a common ruler remain essential.

**Decision.** Prefer the two bearings if those directions and the fixed stations are available. Reserve the three signals to check the clock conversion. For a distorted waveform, [four local readings](wick_front.md) test a delay separately from amplitude. The analytic and numerical controls establish what these readings imply. Physical station keeping, a common response and an independent coupling on the signed v4 preparation remain open. Neither a prepared CFT nor an assigned de Sitter blank supplies them.

[Clock calculation](crossed_tags.py) · [Clock tests](test_crossed_tags.py) · [Bearing calculation](tag_bearing.py) · [Bearing tests](test_tag_bearing.py)

Run from the repository root with
~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.crossed_tags"
.venv/bin/python -B -m "$p.tag_bearing"
~~~
