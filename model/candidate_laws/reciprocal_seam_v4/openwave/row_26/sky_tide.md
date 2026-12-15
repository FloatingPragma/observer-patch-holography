# Can a vanishing scalar return coexist with the predicted gravity?

**No, if the scalar propagates freely on the same geometry and the enclosing entropy balances give a positive, constant exterior mass.** Doubling the radius should divide the extra inward acceleration by four. On the two rims below, zero scalar response would instead more than double any positive inward acceleration. This conclusion uses a weighted comparison of pairs of marks on the central observer's clock. It needs no assumed size for Newton's constant.

The [tested linear probes](mark_tail.md) lose this response in the independent-channel field limit. The result excludes using those probes, that limit and the proposed geometric interpretation together. It leaves open whether a different signal, a different joint preparation or a different propagation rule realizes the common geometry in v4. There is no measurement here of zero gravity.

[Three directions without the scalar equation](../row_27/cone_front.md) · [Mean attraction from one volume survey](tide_mean.md) · [Predictions](sky_tide.json) · [Calculation](sky_tide.py) · [Independent curvature and timing checks](test_sky_tide.py) · [Finite implications in Lean](SkyTide.lean) · [Entropy comparison](sky_volume.md)

## 2a · One comparison at the centre

Keep C's [wide or narrow pulse](six_marks.md), counting two continuing writes per sweep and the supplied conversion to labels \(s=1/8+n/N\). Each chosen radius r selects **a pair of clock marks** on C's blank history,
\[
 a=\tfrac12\exp(T-\operatorname{atanh} r),\qquad
 b=\tfrac12\exp(T+\operatorname{atanh} r).
\]
Here T labels a reference section, \(T=\log(2\sqrt{ab})\). For constant T the geometric mean of the marks stays fixed. Keeping the arithmetic mean fixed would mix sections. Use \(|T|\le .05\) within the [support window](../row_27/pulse_window.md) so both stops fit the 770-sweep calibration, and fresh copies with preset early and late operations. At T=0 the nearest stops at N=960 are 252 and 500 for Inner at \(u=1/4\), 157 and 711 for Outer at \(v=1/2\). Those rounded marks illustrate scheduling. The continuum test uses smooth windows within the band, and takes no finite stop as an exact continuum event.

Let \(H=1-r^2,\ q=\sqrt H\), and Z be the slope of \(8\pi\) times the retarded response from a to b. On the [canonical test-scalar hypothesis](mark_tail.md) the direct return has no support at the two distinct marks in the blank. A first variation gives \(Z=H\,\delta C_{\theta\phi\theta\phi}\), with orthonormal angular directions. A small change of gain or event labels alone cannot manufacture this tail. The required comparison is
\[
 W(T)=3\int_u^v \frac{Z(T,r)}{r q}\,dr .
\]
One may sample r with density proportional to \(1/(rq)\). Two endpoint samples of Z alone do not give W. The uniform guide bound applies to all these delays. [Smooth clock windows](mark_smear.md) also test what happens if the number of directions increases more slowly. For distributional convergence first smooth the radial cutoff and average in T. The transformation from \((T,r)\) to \((a,b)\) is regular here. Use equality for all separated smooth product tests to identify the kernel on this open set, then take the endpoint limit of the smooth geometric expression.

## 2b · Derivation without assuming a gravitational equation

Take any smooth untrapped spherical perturbation of the unit de Sitter reference in orthogonal areal coordinates,
\[
 ds^2=-N^2 dT^2+dr^2/F+r^2d\Omega^2,\quad N_0=q,\quad F_0=H .
\]
Here N denotes a lapse. Observers identify r by area, F by proper radial survey or both [null expansions](sky_tensor.md), and measure a free release on the probe's own proper clock. Define the first variations at fixed r
\[
 M=-r\delta F/2,\qquad
 D=-r^2\delta(d^2r/d\tau^2)_{\rm rest}=r^2\delta(F N_r/N).
\]
The blank outward acceleration is subtracted. The release test requires a body that follows the metric. A [clock comparison](clock_balance.md) can replace the release under its stated conditions.

Put \(g=FN_r/N\). In the two-dimensional radial metric with scalar curvature \(\mathcal R_2\), the angular curvature identity is
\[
 3 C_{\theta\phi\theta\phi}=\frac{1-F}{r^2}+\frac{F_r/2+g}{r}+
 \frac{\mathcal R_2}{2},\quad
 \frac{\mathcal R_2}{2}=-g_r-\frac{g(g-F_r/2)}F+
 \frac{\sqrt F}{N}\partial_T\left(\frac{\partial_T(F^{-1/2})}{N}\right).
\]
Expanding about the blank and collecting derivatives gives
\[
 \partial_r\left(\frac{qD}{r^3}+\frac{(1-2r^2)M}{q r^3}\right)
 =-\frac{3Z}{rq}-\frac{M-M_{TT}}{r^2 q^3}.
\]
The [symbolic test](test_sky_tide.py) builds the radial connection directly with independent lapse and mass functions of both coordinates.

**Spatial input.** The slope of shell volume per \(4\pi\,dr\) is \(rM/q^3\). Thus the [difference of entropy balances](shell_readout.md) on *every* enclosing subinterval, with one positive η and the same conserved energy E, gives \(M=E/(4\eta)>0\) there. A single pair of balances only fixes a weighted mean. Constancy also follows under the distinct [angular response hypotheses](sky_tensor.md) with a positive gain. Neither spatial input has been measured as physical geometry on these paths.

**Time input.** Require M constant on the band for a neighbourhood of T. A single section would allow \(M_{TT}=-6H^2 M/r^2\) there. It could then mask the full Z while \(D=M\) on that section. For a normalized compact time window f, integrating by parts replaces \(\int f(M-M_{TT})\) by \(\int (f-f'')M\). This version tests neighbouring sections using volume readings and a known weight. Rapidly varying windows can amplify errors.

## One number that the three readings must share

Under the constant M premise set \(x_r=q/r,\ B_r=q/r^3=x_r+x_r^3\), and \(Y_r=B_r(D_r-M)+2Mx_r^3\), with subscripts here denoting locations. Integrating the identity gives
\[
 \boxed{Y_u-Y_v=W}.
\]
For \(D=M\) it predicts \(W=2M(x_u^3-x_v^3)=105.797196\,M\). This response and one independently anchored value \(D_u=M\) force \(D_v=M\). Repeating on subintervals gives the entire radial profile. With the calibrated scalar interpretation of the finite sign energies, \(M=b_{\rm gain} E\) would predict W per unit gain of 1461.29 and 2704.48. Those numbers use the N=960 estimates for planning. They are not a measured source-to-gravity conversion.

For **W=0** the same equation instead gives
\[
 D_v=8.944272\,D_u+7.326238\,M .
\]
For any positive \(M,D_u\), the extra inward acceleration \(D_v/v^2\) then exceeds \(2.236\) times \(D_u/u^2\). This excludes *any* common positive inverse-square coefficient at these two radii, including a fitted one. It follows from the central signal and the geometry assumptions alone.

[SkyTide.error_budget](SkyTide.lean) gives a finite version. If \(|W|\le z\), \(|D_i-M|\le e\) and the integrated identity has error at most \(\delta\), then
\[
 2M(x_u^3-x_v^3)\le(B_u+B_v)e+z+\delta .
\]
With \(z=\delta=0\) the sharp lower bound is \(e_{\min}/M\approx1.535609\). The zero-tail family \(D/M=1-2q^2+k r^3/q\) attains opposite endpoint errors for a suitable k. In a static survey with \(|M(r)-M|\le d\), the endpoint and integral uncertainty contributes at most
\[
 d\left[\sum_{r=u,v}\frac{|1-2r^2|}{q r^3}+\int_u^v\frac{dr}{r^2 q^3}\right]<64.916d .
\]
Even if both readings have the same absolute tolerance and Z vanishes, that tolerance must reach .79064 M. Time variation, finite clock resolution and systematic calibration errors require their own bounds.

**Decision.** The [actual current comparison](mark_tail.md) has W tending to zero on the tested refinement. A positive-strength interpretation now needs independent evidence for a signal with a surviving response, or for a different physical propagation account that predicts the clock, light and release readings. The [constructed pressure response](sky_pressure.md) alone supplies no such detector.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.sky_tide` from the repository root.
