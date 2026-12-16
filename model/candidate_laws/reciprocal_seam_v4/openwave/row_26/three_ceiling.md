# Two grazing passages bound free fall throughout a shell

**Two one-sided entropy bounds let Inner and Outer predict every intermediate release from three numbers.** No assumption of constant clock and space gains is needed. The prediction has a uniform error bound, even when the two entropy inequalities hold only up to integrated errors.

[Lean checks](ThreeCeiling.lean) · [Metric calculation, ray replay and controls](test_three_ceiling.py)

## 2a · The three readings

Use the same [compact pulse and blank](pulse_curve.md) on a common static spherical exterior with fixed areal rims \(u=1/4,\ v=1/2\). Use matched events on the observers' calibrated clocks within the [empty window](../row_27/pulse_window.md). At **each** rim record a [simple grazing turn](crossing_rays.md). Nearby relays report areal radius r, azimuth Φ and bearing θ from outward radial in the local rest frame. Repeat on fresh copies if needed. Include missed signals, finite sampling, turning-point alignment and ruler errors. These are short local passages, with no requirement that the same ray turn at both rims.

Assume a smooth common metric \(-N^2dt^2+dr^2/F+r^2d\Omega^2\) for light and free probes, with \(N,F>0\), and unit de Sitter blank \(N_0^2=F_0=q^2=1-r^2\). Take first right variations δ at fixed r. At tangency
\[
 B=d^2r/d\Phi^2,\quad L=d\theta/d\Phi,\quad
 F=(B/(rL))^2,\qquad B=rF-r^2 F\partial_r\log N.
\]
The first identity follows from \(dr/d\Phi=r\sqrt F\cot\theta\), the second from the null geodesic equation. With \(B_0=r,\ L_0=-1/q\), form
\[
 m=-r\,\delta F/2=-q^2(\delta B+rq\,\delta L),\qquad
 D=-\delta B-2m,\qquad J=D+6m.
\]
Keep **\(D(u),J(u),J(v)\)**. These angular comparisons use no massive probe. A body released at rest has initial areal acceleration \(-F\partial_r\log N\) on its proper clock, so its extra inward acceleration is \(D/r^2\).

## 2b · The extension between the rims

Require the [local fixed-volume comparison](pressure_balance.md) on the same open empty collar. At each radius use small geodesic balls at rest and in the single inclined frame
\[
 U=(\sqrt{2+a},\sqrt a,1,0),\qquad a=1/(2q^2)
\]
in the rest, radial and two transverse axes. Let \(b_0,b_U\) be the right derivatives of entropy plus η times whole proper area, at fixed proper volume, divided by \(4\pi\ell^4/15\) in the shrinking-ball limit. Use matched unit frames and a common vacuum subtraction. Take the drive derivative first. With negligible leading matter term and controlled remainders the [small-ball identity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L126-L160) gives \(E_i=-b_i/\eta=\delta G(i,i)\), where G is the Einstein tensor. Assume \(b_0,b_U\le0\) throughout, for instance from [attained ceilings](SteadyBounds.lean). No exterior field equation is assumed.

Write the tensor variation as \(\operatorname{diag}(\rho,p,t,t)\). The [static curvature identity](one_ricci.md#why-one-curvature-component-suffices) gives \(D'/r^2=a(\rho+p)+t\). Also \(\rho=2m'/r^2\) by differentiating \(G_{00}=(1-F-rF')/r^2\) in the unit rest frame. Thus \(E_U=(2+a)\rho+ap+t=D'/r^2+2\rho\). In particular,
\[
 (2m)'=r^2 E_0,\qquad W' = r^2 E_U,\quad W=D+4m.
\]
Both profiles are nondecreasing. Their sum is J. **Even \(J(v)\le J(u)\) forces both constant**, saturating both local bounds. Hence \(D(r)=D(u)\) throughout. A positive Inner value gives an inward inverse square. The held prediction at Middle is \(64D(u)/9\) in acceleration units.

For the strength, independently weigh the source and establish the [area scale](shell_scale.md) before testing \(D(u)=T=E/(4\eta)\). Checking \(m(u)=[J(u)-D(u)]/6=T\) as well gives the [difference of enclosing balances](shell_readout.md) since \(\delta V/(4\pi)=\int m\,d(1/q)\). The [two pulse forecasts](three_rims.json) for \(\eta T\) are 3.550542 and 7.101083. A constant \(m\ne D\) passes the two signs and J equality.

**Option with three ceilings.** At rest, and with squared hyperbolic sine 2 separately in the radial and transverse directions, suppose the corresponding \(E_0,E_r,E_t\) are nonnegative. Now \(W'/r^2=[(1-a)E_0+aE_r+E_t]/2\) has strictly positive coefficients on this band. Thus \(W(v)\le W(u)\) alone forces all three to vanish. Then \(\rho=p=0\) and \(p=2(D-m)/r^3\) gives \(D=m=W(u)/5\) without retaining Inner's split. This version requires only one combined number per rim, at the price of an additional local sign.

## Resolution and controls

Let \(\Delta=J(v)-J(u)\). For any trial radius put \(x=W(r)-W(u),\ y=2[m(r)-m(u)]\). Then \(x,y\ge0,\ x+y\le\Delta\), so
\[
 -2\Delta\le D(r)-D(u)=x-2y\le\Delta .
\]
Both endpoints are sharp for these three readings. Vary only m or only W monotonically. With \(e_i=\int_u^v r^2\max(0,-E_i)\,dr\), the bounds become \(-2\Delta-3e_U-2e_0\) and \(\Delta+e_U+3e_0\). Indeed x and y are bounded below by minus their respective errors to the left of r, and their sum is at most Δ plus the two errors to its right. Use an upper bound for Δ and the measured interval for \(D(u)\). With all four angular combinations available the exact signs give the sharper bracket \(W(u)-4m(v)\le D(r)\le W(v)-4m(u)\).

**Controls.** Put \(z=(r-u)/(v-u), f=16z^2(1-z)^2\). The pairs \((m,W)=(1+f,5)\) and \((1,5-2f)\) match the unit target at both rims. Each keeps one ceiling saturated and violates the other. At Middle they give \(D=-3,-1\) respectively. Both are regular static variations on this band. Set \(\delta F=-2m/r\) and integrate \((\delta\log N)'=(D/r^2-2m/q^2)/q^2\). The checks also reconstruct the unit target from finite angular samples on a supplied metric.

The sign coverage, physical area and range calibration, stationary exterior and same-source grazing tracks are open on v4. The [guide marks](six_marks.md) establish a source comparison. Their travel in a common responding geometry is a separate premise.
