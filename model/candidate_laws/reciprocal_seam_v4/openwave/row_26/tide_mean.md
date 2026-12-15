# One outer bearing and one shell volume

**A weighted central return and one grazing bearing at Outer convert the change of one shell volume into a mean free-fall prediction.** The mass inside a sphere can vary with its radius. The prediction requires no pressure equation. A positive mean guarantees extra inward acceleration somewhere in the shell. Establishing an inverse-square profile needs further comparisons.

## 2a · What the observers compare

Keep the [same wide or narrow pulse, blank and clock labels](sky_tide.md). Match the drive variation and event section in a smooth spherical geometry common to the signals, survey and freely released bodies. Use unit de Sitter radius on the blank. Set \(u=1/4,\ v=1/2,\ q^2=1-r^2,\ s^2=1-2r^2\). The construction works for \(0<u<v<1/\sqrt2\).

* Surveyors measure \(S=\delta V_{\rm shell}/(4\pi)\) between fixed **areal** radii. They can integrate \(r^2/\sqrt F\) using the [two radial null expansions](sky_tensor.md), \(F=-r^2\theta_+\theta_-/4\) for null tangents given by a common unit time axis plus or minus the unit radial axis. Another route uses the [two enclosing entropy balances](shell_readout.md) if independently established with the same area coefficient and rim convention.
* Outer measures \(U_v=\delta(d\theta/d\Phi)\) as a light ray grazes its rim. Here θ is the local bearing from outward radial and Φ the increasing azimuth. Use neighbouring directions and a controlled short-angle limit on matched copies. Calibrate the radial frame and the zero of tangency on both arms.
* C estimates \(W_p=3\int_u^v p Z\,dr/(r q)\) by sampling pairs of marks with radius density proportional to \(p/(rq)\) and restoring the normalization. Here Z is the [retarded scalar slope](mark_tail.md) in the \(8\pi\) convention, requiring the canonical test-scalar correspondence. Alternatively the [light-front comparison](../row_27/cone_front.md) gives the same geometric input \(3Z=\operatorname{csch}^2 x\,\delta K\) for \(x=\operatorname{atanh}r\) and the Gaussian curvature K of the radial two-metric divided by angular radius squared.

Use a common T section or normalized smooth window within \(|T|<.05\), smoothing the radial cutoffs before taking limits. The [guide limit](sky_tide.md) gives zero for this scalar statistic under its linear probe and refinement restrictions. Whether that signal measures the same geometry as a release remains open. The other readings and the geometric examples below are conditional.

## 2b · Why one shell suffices for the mean

In the [areal chart](sky_tide.md) use the first variations \(M=-r\delta F/2,\ D=-r^2\delta(d^2r/d\tau^2)_{\rm rest}\), with τ the released body's proper time. Put
\[
 A=q/r^3,\qquad c=s^2/(qr^3),\qquad j=1/(r^2 q^3),\qquad w=r/q^3.
\]
Then \(S=\int wM\,dr\). The [grazing identity](section_rays.md#hold-out-both-readings-for-ow-27) gives \(rqU=D+(2-1/q^2)M\). Consequently the combination \(B=AD+cM\) is exactly \(q^2 U/r^2\). Only its outer value enters.

Choose the weight **before** observing the drive,
\[
 p(r)=\frac{q(r)}{s(r)}\int_u^r\frac{y^4}{q(y)^3s(y)}\,dy .
\]
It solves \(cp'-jp=w,\ p(u)=0\), so \(p'>0\). Multiply the [tidal identity](sky_tide.md#2b--derivation-without-assuming-a-gravitational-equation) \(B'=-3Z/(rq)-j(M-M_{TT})\) by p and integrate by parts. With \(L=\int A p'\,dr,\ R=p(v)q(v)^2/v^2\), the result for \(M_{TT}=0\) is
\[
 \boxed{\displaystyle \langle D\rangle_{A p'} =
 \frac{\int A p'D\,dr}{L}=\frac{W_p+R U_v-S}{L}.}
\]
All integrals without bounds cover the shell on the same section. Constancy of M in time suffices. With time dependence subtract \(\int p j M_{TT}\,dr\) from the numerator, where T is the reference static time. One volume snapshot gives no bound on that term. For the stated radii \(L\simeq.161274073,\ R\simeq.038615803\). Absolute errors in the three readings cost at most \((e_W+R e_U+e_S)/L\) in the mean, plus \(0.037031\sup|M_{TT}|\) if the time term is omitted. Allow separately for spatial coverage, clock calibration and differentiation.

## Discriminating controls

Write \(\bar M=S/\Delta(1/q)\), where \(\Delta(1/q)\simeq.121904979\). For strength \(m_*>0\) the static exterior \(F=N^2=q^2-2\epsilon m_*/r\) predicts, per \(m_*\),

| Shell mean | Outer slope | Weighted return | Mean D |
| ---: | ---: | ---: | ---: |
| 1 | 3.849002 | .134547 | 1 |

The shell and return targets alone would force \(\langle D\rangle> .078\,m_*\) if Outer found just \(U_v\ge0\). With \(W_p=0\), extra attraction somewhere still follows if \(U_v>\Delta(1/q)\bar M/R\), or about \(3.156868\,\bar M\). A measured outer slope equal to the table and the same shell would then give only \(.165726\,m_*\) for the mean.

The [direct checks](test_tide_mean.py) differentiate the volume element, grazing slope, angular Weyl curvature and geodesic release. Keeping the displayed F, set \(N=\sqrt F\exp[\epsilon m_*(2/r+k/q)]\) on the band. Then Z vanishes and \(D/m_*=1-2q^2+kr^3/q\). Taking \(k=2(q_v/v)^3\) preserves the outer slope in the table. Taking \(k=0\) gives the same shell and zero return but a **negative** mean D. The formulas are local to the annulus and can be smoothly cut off away from it.

Thus inserting the static exterior value of \(B(v)\) would supply a missing response by assumption. An independent bearing tests it. Identifying \(m_*=E/(4\eta)\) also requires a separate strength calibration and the [paired balance](shell_readout.md) on this very source. No such physical calibration follows from these metric controls.
