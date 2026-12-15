# Two clock comparisons decide the inverse-square test on a stationary band

**Take an early-return frequency and an arrival spacing at each radar range.** One integral of those readings tests the Newton response. A second tests whether the change of spatial volume agrees with the entropy prediction. Each can fail while the other passes. No independent area ruler, marker density or local entropy signs enter this route.

[Clock predictions](shell_cone.json) · [Calculation](shell_cone.py) · [Tests with independently distorted metrics](test_shell_cone.py) · [Newton implication in Lean](ConeNewton.lean) · [Held light path](../row_27/cone_ray.md)

These are implications for a smooth stationary spherical band with calibrated clocks and direct reciprocal light. The observers must identify the same source, event and rest section, and freely released bodies must follow the same geometry. These physical identifications remain open on v4. The two comparisons are profiles across the band. A finite list of radii cannot certify an arbitrary profile.

## 2a · What each observer records

Use the [compact pulse](shell_readout.md) in a unit de Sitter reference, with \(h=1-r^2,\ q=\sqrt h\). D measures its energy E independently. C measures the change of matter entropy on enclosing balls. Choose Middle at areal radius \(w=3/8\). Use \(1/4\le r\le1/2\). The reference clock unit fixes \(N(w)=q_w\) on each arm. Middle records half the corrected radial round trip divided by \(q_w\), with a minus sign inwards. This defines signed range x. Write the common static metric as
\[
 ds^2=N^2(-dt^2+dx^2)+R^2d\Omega^2 .
\]
On the reference \(R=r\), \(dx=dr/h\). At a fixed radar address x keep the reference label r on both arms. No observer has to read t.

* Middle sends two tags. The local home records their [arrival spacing](middle_clock.md) relative to Middle's emission spacing. That ratio is \(N/q_w\). Call its fractional first change b.
* At the same address the home times a prompt return to a uniformly chosen respondent on its own rim. The event is a corrected **half** return by local elapsed time τ. Call its probability P. The [leading cone coefficient](rim_series.md) is \(L=\lim_{\tau\downarrow0}P/\tau^2=1/(4R^2)\), since the nearby prompt path has length \(R\theta+o(\theta)\). Call its fractional first change e. This gives \(\delta R=-r e/2\). Check that Middle keeps its radius.

Use each home’s own written intervals or modular times calibrated to them. Fixed local gains cancel in e and b between arms when the same calibration follows the address. A gain drift k changes them by −2k and k respectively. Their combination e+2b still tests optical paths. To infer proper geometry control the drift separately. Correct turnaround and loss, retain misses, and verify a reciprocal direct path without shortcuts. Require adequate clock resolution and angular coverage. For the [pulse window](../row_27/pulse_window.md), use separate trials for the radial tags and the short chords, taking interior limits at the endpoints. A fixed minimum tick interval needs an independent extrapolation bound.

## A minimal control for changing respondent weights

The [two-direction detector](angular_caps.md) gives a concrete confounder. If respondents are chosen by the reported separation and the uniform cap fraction at a threshold is u, the chance of a hit is \(\sum p_d u^d\). Its leading coefficient is multiplied by \(p_1\). The fixed-mean-volume drive changes \(p_1=4/27\) by \(13/141000\). Treating this sample as uniform gives a false fractional area slope **−.00062234 on a motionless rim**.

For those continuous reports one fair choice suffices. Hold the first direction fixed. Tilt the comparison axis by cosine \(x_0=\pm1/\sqrt3\) independently of the second report, at a preassigned azimuth. Select the separation from that axis to the second report. Conditional on d the density at cosine y relative to uniform is the azimuthal mean
\[
 {d\over2^{d-1}}\,
 \mathbb E_\phi(1-x_0y-\sqrt{(1-x_0^2)(1-y^2)}\cos\phi)^{d-1}.
\]
It is a polynomial of degree at most three in \(x_0\). The fair pair averages its first three powers exactly as a uniform axis does. The relative density is therefore **one at every separation**, independently of all four weights. [Lean](ConeSwitch.lean) checks the polynomial result and the minimum among mixtures of fixed tilt cosines in this azimuth-averaged instrument. [Direct spinors](test_cone_switch.py) also show the failure at d=5. With the three actual sector mixtures, the forward value alone leaves other two-angle choices. The full law selects the fair pair.

This supplies uniform relative separation as a **selector**. Use it to address independently registered physical respondents, with the first and second reports coming from the prescribed apparatus. Reassigning a label after the flight cannot change a path already taken. A physical response that depends on the selector at fixed endpoints would invalidate the transfer. The pulse calculation uses a supplied uniform survey. It assumes no identification of the Level 202 preparation with the scalar pulse.

## 2b · The shortest test for attraction

Use the same \(T=E/(4\eta)\) as the [two enclosing entropies](shell_readout.md), with η independently fixed before the comparison. All integrals run from w to r and have their usual sign when r is smaller. From b,e alone form
\[
 H(r)={b\over h}+{r^2e\over2h^2}
   -\int_w^r {y(1+y^2)e(y)\over h(y)^3}\,dy
   -T\int_w^r {dy\over y^2h(y)^2}.
\]
**If H vanishes throughout the band, every release there acquires inward acceleration \(T/r^2\) to first order at fixed areal radius.** This tests a change relative to the blank. A single zero of the integral at one radius is insufficient.

For the proof move back to fixed areal r. Let \(J=\delta x=r e/(2h)\), \(n=\delta\ln N=b-rJ\), \(F=(R_x/N)^2\), \(m=-r\,\delta F/2\). From radial light \(dx/dr=1/(N\sqrt F)\) and from the release geodesic \(\ddot r=-F\partial_r\ln N\) at rest,
\[
 hJ'=m/(rh)-n,\qquad D=-r^2\delta\ddot r=r^2(2m/h+h n').
\]
Dots use the released body's proper time. Substitution gives \(H'=(D-T)/(r^2 h^2)\), checked in [ConeNewton](ConeNewton.lean). This proves both directions since \(H(w)=0\). No differentiation of noisy spatial profiles is needed to form H.

## Compare the entropy separately on precisely the same records

The signed change of proper volume between w and r, each held at fixed areal radius, divided by \(4\pi\) is
\[
 B(r)={r^3e\over2q}+\int_w^r{y^2\over q(y)}(b(y)-e(y))\,dy .
\]
The endpoint term restores the radius. The integral changes \(NR^2 dx\) at fixed address. Equivalently \(B'=rm/q^3\). The difference of the two fixed-volume entropy balances predicts \(B=T(1/q_r-1/q_w)\) at each tested radius. Across a whole band this equality forces \(m=T\). At two isolated rims it checks only the corresponding shell integral. The common interior contribution cancels. An absolute balance still needs a reference value.

| Endpoint | e/T | b/T | B/T | Integral of the release weight |
|---|---:|---:|---:|---:|
| Inner | −4.23121 | −1.30468 | −.045924 | −1.626406 |
| Outer | 1.19995 | .63636 | .075981 | 1.014434 |

These forecasts use both equalities. With unit T, adding \(((r-w)/(1/2-w))^2\) to n leaves B unchanged yet moves H at Outer by 1.26874. Adding the same change to m with a compensating \(n'\) preserves H but moves B there by .02847. Tests also compute the accelerations and proper volumes directly in three families of finite perturbed metrics.

For uniform absolute errors \(\epsilon_e,\epsilon_b\) in the first variations, errors in H and B from these inputs are bounded respectively by \(4\epsilon_e/9+4\epsilon_b/3\) and \(.109\epsilon_e+.037\epsilon_b\). The integrated coefficient of e in H has primitive \(r^2/(2h^2)\). In B use \(|r-w|\le1/8\). Add calibration, coverage and T uncertainty separately. Small residuals bound weighted averages of the response. A pointwise bound requires further control between measured settings.

An [interval ratio and one entropy sign](gate_ratio.md) give another route when the receiver's time unit can drift. The [held oblique return](../row_27/cone_ray.md) tests the optical prediction on this geometry. Neither a measured pair of physical profiles nor an independent v4 value of η accompanies these forecasts.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.shell_cone` at the repository root.
