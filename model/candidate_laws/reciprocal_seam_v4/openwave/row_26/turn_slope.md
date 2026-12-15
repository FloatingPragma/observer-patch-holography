# One angular slope predicts a local release

**A calibrated tangent signal can isolate the change in free fall without a volume reading.** Use the blank to choose the pitch. At the same radius on the driven trial, retain just the initial rate of change of bearing with azimuth. A second pitch separates the spatial and clock contributions and therefore tests the area premise as well.

[Finite algebra and derivative](TurnSlope.lean) · [Predictions](turn_slope.json) · [Calculation](turn_slope.py) · [Independent ray integration](test_turn_slope.py) · [Local v4 calibrations](turn_pitch.md) · [One-clock check](../row_27/turn_delays.md)

## 2a · What the observers need to compare

Use the [two compact scalar pulses](shell_readout.md) and the same matched blanks. C compares entropy inside the two rims. D measures the stress independently. Inner and Outer each direct a signal along their own rim. Nearby relays record azimuth Φ and incidence θ relative to outward radial. Orient Φ along travel and use local orthonormal directions. Estimate \(L=d\theta/d\Phi\) at \(\theta=\pi/2\) by a short symmetric arc, or take a one-sided limit for a launch. Keep losses and check steering errors on both sides of tangency. Survey the areal radii by circumference independently. Use exchanged marks to align trials. Each observer counts continuing records including waits or uses modular flow calibrated against those writes. The release prediction refers to the test body's proper clock at the agreed event.

The [Level 4 guide](turn_pitch.md) resolves both required local wave settings. The [Level 202 counters](traffic_forms.md) test how to read a different source. Neither run supplies bearings around the scalar pulse. The following is a **conditional inference**, with the de Sitter blank in common horizon units supplied for the numerical targets.

## 2b · One cancellation

Use the smooth spherical chart of [the light test](crossing_rays.md), \(ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2\), with \(N>0,\ f=\sqrt F>0\). Its coefficients may vary with t. For a body released at rest define
\[
 D_{\rm full}=-r^2\,d^2r/d\tau_{\rm body}^2=r^2F\,\partial_r\log N .
\]
The last equality uses geodesic motion in the shared metric. Assume an isotropic probe in the same local proper units with Hamiltonian \(N\omega(k)\), \(k^2=F p_r^2+j^2/r^2\), and positive wave speed \(v=d\omega/dk\). Here j is angular momentum and the dispersion has no explicit spatial dependence at fixed k. Put \(\alpha=\omega/(kv)\). Light has α=1. The paired phase branches in the guide would cancel a common additive frequency shift.

At tangency \(p_r=0,\ j=rk\). Hamilton's equations give \(\dot p_r=-\omega\,\partial_r N+Nvk/r\) and \(\dot\Phi=Nv/r\). Differentiate \(\cos\theta=fp_r/k\) there. Terms in derivatives of f and k drop out. Thus
\[
 L=-f+\frac{\alpha D_{\rm full}}{rf},
 \qquad D_{\rm full}=-\frac{rL^2}{4\alpha}
                 +\frac r\alpha(f+L/2)^2 .
\]
The [Lean calculation](TurnSlope.lean) starts at the first equality. On a blank with \(D_0<0\), choose a positive attainable α so that \(L_0=-2f_0\). This makes the square vanish. Then a **finite decrease in |L|** forces an increase of at least \(r(L_0^2-L^2)/(4\alpha)\) in the inward coefficient at fixed α. This measures a difference from the blank. The total acceleration can remain outward.

For drive derivative δ on the same rim, with \(D=\delta D_{\rm full}\), the square drops out exactly at first order:
\[
 D=\frac{rf_0}{\alpha}\,\delta L .
\]
On a unit de Sitter blank \(f_0=q=\sqrt{1-r^2},\ D_0=-r^3\), hence \(\alpha=q^2/r^2\) and \(D=r^3\delta L/q\). Ordinary light alone matches at \(r=1/\sqrt2\). No static exterior or small spatial response was assumed. An independently measured drift in α requires using \(\delta L+r^2\delta\alpha/q\) in place of \(\delta L\).

The [two-pitch construction](turn_pair.md) produces this same combination in a medium with varying detuning and fixed exchange angle. The [two-moment check](turn_balance.md) tests a full band when the common calibration is available.

## Minimal comparison with the entropy prediction

For the supplied [enclosing regions](null_shell.md), put \(x=1/q,\ W=rY_r/(2q)\) where \(Y_r\) is the entropy slope with the specified subtraction. The independent field calculation gives \(\Delta W=\pi E\Delta x\). Fix the physical entropy per area η by a [separate calibration](shell_scale.md) before reading L. Test
\[
 \boxed{\frac{r^3}{q}\,\delta L(r)
         =\frac{\Delta W}{4\pi\eta\,\Delta x}
         =\frac E{4\eta}} .
\]
This one equality per tested radius suffices for the release reading **if** the preceding common geometry and source premises hold. Its test has no freely fitted response. The right side comes from C and D. The left side must come from a separate angular experiment. A successful pointwise comparison predicts an extra inward acceleration \(E/(4\eta r^2)\). Two stations test a factor of four. A full interval needs coverage or a theorem extending the result.

| Station | r | α | Required η δL, wide pulse | Required η times extra inward acceleration |
|---|---:|---:|---:|---:|
| Inner | 1/4 | 15 | 220.019014 | 56.808665 |
| Held rim | 3/8 | 55/9 | 62.415457 | 25.248296 |
| Outer | 1/2 | 3 | 24.598874 | 14.202166 |

The narrower pulse doubles all three responses. Even before absolute calibration, the predicted Inner to Outer angular ratio is \(4\sqrt5\). Include the two slope errors with their respective weights \(r^3/q\), plus calibration and finite-arc errors. For an exact initial tangency, a bound h on the third azimuth derivative of θ over a symmetric arc of half-width b and absolute angular error e give \(hb^2/6+e/b\) on L before differencing drives.

## How to distinguish spatial balance from a matching pull

At one event use both settings a=3 and b=15. With \(u=(L_b-L_a)/(b-a)\), the exact inverse is \(f=au-L_a,\ D_{\rm full}=rfu\). Require positive f. On the de Sitter blank let \(A_i=rq\,\delta L_i\). The two drive readings give
\[
 m=-r\,\delta F/2=\frac{bA_a-aA_b}{b-a},\qquad
 D=\frac{A_b-A_a}{b-a}+\frac{r^2}{q^2}m.
\]
Now the [shell volume response](section_rays.md) is \(4\pi\int m\,dx\). Compare its η multiple directly with \(\Delta W\). The matched slope alone allows \(m=0,D=1\), giving the same release as \(m=D=1\). A spatial response alone allows \(m=1,D=0\). Thus a successful release comparison by itself still leaves fixed-volume entropy stationarity undecided.

**Control for refraction.** A local variation in the dispersion adds \(rf\,(\partial_r\omega)_k/(kv)\) to L. The tests integrate a spatial gap gradient giving a positive signal even at zero extra pull. They also integrate changing metric coefficients with independent m and D. Measure pitch, clock and current on neighbouring guides, use the [independent return](../row_27/turn_delays.md), and require propagation in the same geometry as the body. A gradient of the local gap, a different momentum origin or an uncalibrated clock can otherwise change the inference. Those physical identifications and the unfitted η remain open on v4.
