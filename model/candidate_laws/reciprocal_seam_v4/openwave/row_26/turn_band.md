# One light path tests two consequences of the entropy prediction

**One set of bearings can measure separate weighted averages of free fall and spatial deformation.** Only the two rims need physical radius labels. With a complete optical profile there is a stronger result. A single radial curvature comparison that keeps either sign throughout the band then suffices to force both responses pointwise. A smooth control passes every optical comparison and changes both local pulls when this sign premise is dropped.

[Finite identities](TurnBand.lean) · [Predictions and controls](turn_band.json) · [Angular integral](turn_band.py) · [Independent release and finite sampling checks](test_turn_band.py) · [Spatial integral](spatial_band.md) · [Held light test](../row_27/optical_rings.md)

**If a third radius can be surveyed**, [two launches](two_launch.md) require only four landing azimuths. Instead of a signed contrast, that route uses two individual signs. The [one-track version](three_rims.md) needs two angular averages and an endpoint ratio.

## 2a · A trial with two radius labels

On fresh, matched copies of the [compact trial](shell_readout.md), C compares the entropy response of the enclosing regions. D independently weighs the pulse. Inner and Outer agree on the two rim events and identify their areal radii \(0<u<v<1/\sqrt2\) by circumference. Use reference horizon units and light speed one. Each station counts its continuing writes including waits, or calibrates modular flow against them. The [support windows](release_count.md) admit the two short bands [.20,.25] and [.40,.50]. The [.25,.50] example uses the [longer one-way window](../row_27/pulse_window.md). Stationarity of the **geometry** during these trials is an additional premise.

Send one direct outward ray at launch sine 1/2. Use the [same angle records](../row_27/optical_rings.md) on each drive arm. Stations report incidence θ from outward radial and azimuth Φ in the common plane, retaining misses and identifying the track by exchanged marks. Use repeated preparations if readings disturb it. Retain a second launch at sine 1/3 to test the landing azimuth and the excess round-trip interval on Inner's own clock on the short bands. No clock synchronization or conversion from scheduler counts enters.

Test the [independent source prediction](pressure_balance.md) in these units. For \(q^2=1-r^2,\ x=1/q\), the weighted central entropy response W of the supplied scalar pulse gives \(\Delta W=\pi E\Delta x\). Fix the positive area coefficient η independently, including the [curvature ambiguity](shell_scale.md). The prediction is
\[
 T=\frac{\Delta W}{4\pi\eta\,\Delta x}=\frac{E}{4\eta}.
\]
Neither angular inverse below takes T as input. The source's physical realization, common clock, ruler and probe geometry, and calibration of η on v4 are open. The numerical checks use **synthetic metrics** only.

## 2b · Infer release without interior rulers

Use a smooth stationary spherical metric \(-N^2dt^2+dr^2/F+r^2d\Omega^2\), \(f=\sqrt F>0,\ N>0\). Assume null and massive free geodesics of this same metric. Fix the time coordinate separately on every preparation by \(N(u)=q_u\). From the angular report alone,
\[
 R=r/N=\frac{u\sin\theta_u}{q_u\sin\theta},\qquad
 d\chi=\frac{dr}{Nf}=R\cot\theta\,d\Phi .
\]
These follow from angular momentum and frequency conservation and local orthonormal directions. Use a monotone optical radius \(R<1\). Put \(s=\sqrt{1-2r^2}\). Compute two numbers per trial
\[
 J=\int \frac{2R}{(1-R^2)^{3/2}}\,d\chi,\qquad
 J_m=\int\frac{d\chi}{R}.
\]
The second is the [spatial test](spatial_band.md). Write δ for the same first drive variation throughout. On the supplied unit de Sitter blank \(N=f=q\), set \(n=\delta\log N,\ m=-r\,\delta F/2\) at fixed r. Define \(D=-r^2\delta(d^2r/d\tau_{\rm body}^2)\) for a massive probe released at rest. Then
\[
 \boxed{\int_u^v\frac{D\,dr}{r^2s^3}
   =\delta J-\frac{q_v^2}{s_v^3}\,\delta\log(R_v/R_u)},
 \qquad
 \int_u^v\frac{m\,dr}{r^2q^3}=\delta J_m .
\]
Divide by the two positive weight integrals, respectively \([-s/r+2r/s]_u^v\) and \([r/q-q/r]_u^v\). Test each mean against T. With a nonzero positive first mean, continuity forces an extra inward response somewhere. A local change of pull at a preselected radius requires more.

**Proof.** The geodesic equation gives \(D=r^2 q^2 n'+2r^2m/q^2\). At fixed r, \(d\chi/dr\) has relative change \(-n+m/(rq^2)\), and \(\delta\log R=-n\). Differentiating J gives the integrand \(j=2m/(q^2s^3)-2r(2-r^2)n/s^5\). Direct differentiation gives
\[
 \frac{D}{r^2s^3}=j+\left(\frac{q^2 n}{s^3}\right)' .
\]
Inner has \(n(u)=0\), and \(n(v)=-\delta\log(R_v/R_u)\). This proves the boundary correction. Leaving out that term reverses the inferred sign in the unit inverse-square control. The [Lean checks](TurnBand.lean) start from the differential inputs and verify the derivative, endpoint and finite-sum steps. The optical and geodesic identifications are physical premises.

## When one sign proves the pointwise result

Measure the **full** profile \(h=dR/d\chi\) against R, including the endpoint ratio. The following are the no-fit optical targets. Use the blank parameter \(R=r/q\) to label the profile, with derivatives taken at fixed R for h,
\[
 \delta\log(R_v/R_u)=-n_T(v),\qquad
 \delta\log h\big|_R=\frac{r^2 T}{u q_u^2}-\frac{2T}r ,
 \qquad n_T(r)=T\left(\frac1{u q_u^2}-\frac1{r q^2}\right).
\]
These equalities on optical data can hold for many different local accelerations. There is no need to assume an exterior gravitational field equation.

Indeed \(h=f(1-r\partial_r\log N)\). At fixed R, \(\delta r=rq^2 n\). Therefore \(y=\delta\log h|_R=-m/(rq^2)-rq^2 n'+r^2n\). Substitution of \(m=T,\ n=n_T\) gives the targets. Conversely if the targets hold, put \(\psi=q^2(n-n_T)\). The two anchors give \(\psi(u)=\psi(v)=0\). Solving the equation for y and substituting into D gives **all** residuals
\[
 m-T=-r^2 q^2\psi'-r^3\psi,\qquad
 D-T=r^2s^2\psi'+2r^3\psi .
\]
They drop out of both weighted averages. In particular the change in the first integrand is \((\psi/s)'\). But
\[
 \boxed{\left(\frac{\psi}{\sqrt{2-3r^2}}\right)'
    =\frac{D-m}{r^2(2-3r^2)^{3/2}}.}
\]
If \(D-m\) has either weak sign throughout the band, the left primitive is monotone with both ends zero. It vanishes, so \(m=D=T\) pointwise. This is the [pressure implication](TurnBand.lean). No particular value of the radial term was supplied.

**What OPH would have to show.** In the [local small-ball comparison](pressure_balance.md) take the fixed-volume entropy plus area residuals in the rest frame and two opposite radial boosts on the same empty collar. The combination \(B=(b_++b_- -2(1+a^2)b_n)/(2a^2)\) at nonzero boost parameter a equals \(-2\eta(D-m)/r^3\) in the shrinking-ball limit under the [quantitative small-ball hypotheses](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L126-L160). Use matched orthonormal frames, a common vacuum subtraction, zero leading matter contraction on the collar and entropy and area remainders smaller than fourth order in ball radius. A finite error bound on its own leaves the sign undecided. Thus **either one-sided inequality on this combination everywhere** suffices with the optical targets. A measured sign at isolated radii or an entropy capacity bound alone does not give it. Another way to fix the release alone is to use both separated positive-weight means of D and the [one Ricci sign](one_ricci.md).

The implication gives a free-release prediction \(-\delta(d^2r/d\tau_{\rm body}^2)=E/(4\eta r^2)\) and the [proper volume response](spatial_band.md) \(d(\delta V)=4\pi T\,dx\). This fixes the **difference** of the weighted entropy balances. Absolute stationarity needs one independent reference balance and a proof for the admitted variations. The sign argument is exact. With errors, bounding the size of ψ alone leaves its derivative and the pointwise pull uncontrolled.

## Independent controls and resolution

* Six control geometries on three bands at three launch sines give 54 checks of the angular inverse against direct integration of the free-release prediction. Absolute discrepancies are below \(10^{-8}\) in the normalized mean. With \(m=1,D=0\) the spatial test responds alone. With \(m=0,D=1\) the release test responds alone.
* On [.25,.50] the unit inverse-square control gives \(\delta J=-.186978\) and rim term −3.394113, hence mean 1. The [smooth conformal variation](../row_27/turn_clock.md) added to that control keeps both first-order optical targets and both means. It changes the endpoint D values from (1,1) to (2,2). Its radial term changes sign. This is why the extra inequality matters.
* With 65 reports on the two short bands, the [light controls](../row_27/optical_rings.md) share radial travel time. Their J intervals on the first band are [.0260620,.0264025] and [.0265439,.0268852]. On the second they are [.1958436,.1996239] and [.2034018,.2073085]. For fixed u and launch, \(2R^2\cot\theta/(1-R^2)^{3/2}\) increases as the incidence sine drops. Bracket each azimuth bin by its endpoint bounds allowing \(10^{-5}\) on each sine and \(10^{-7}\) on each azimuth. The test independently integrates the metric. These intervals describe finite angular controls. A drive derivative requires its own smaller error after differencing, together with a bound on nonlinear variation and calibration drift.

The missing v4 result is a matched optical record and radial comparison for that same weighed source. Existing [local wave launches](turn_pair.md) and [entropy counts](traffic_forms.md) supply different preparations.
