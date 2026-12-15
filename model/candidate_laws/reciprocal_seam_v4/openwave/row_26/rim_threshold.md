# A single comparison of short return bits

**An exact zero of one mean-square discrepancy suffices for the full radial law on a static band.** It needs no local entropy inequalities and no fit of the sixth-order term. A small positive discrepancy has a much weaker implication. The test uses more settings than two pooled means.

[Calculation](rim_threshold.py) · [Expected frequencies](rim_threshold.json) · [Independent ray shooting](test_rim_threshold.py) · [Local series](rim_series.md) · [Inversion](rim_echo.md)

## 2a · What to ask

Use the [compact pulse and blank](pulse_curve.md) and the independent source reading \(T=E/(4\eta)\), with η fixed separately. Work in horizon units with light speed one. At a home on areal rim R select a respondent uniformly in solid angle on that rim. Ask whether the corrected half return on the **home's proper clock** is at most τ. Mark failures, calibrate losses and turnaround, and verify uniform coverage. Use direct, reciprocal light in one smooth stationary spherical geometry shared with the release probes. Compare fixed areal R, fixed proper threshold and fixed apparatus across preparations. These are physical requirements.

Let \(u=1/4,\ v=1/2,\ h(r)=1-r^2,\ q_r=\sqrt{h(r)}\). Draw R and s with full support on
\[
 u<R<v,\qquad 0<s<.1,\qquad q_R\cosh(s/2)<q_u .
\]
Set \(\tau=q_Rs\). On the unit de Sitter blank this keeps the chord above u. An emission at reference time −.095 ends by .105 at threshold, within the [prepared window](../row_27/pulse_window.md). Overheads must fit too. Use a smooth extension or an appropriate clearance for finite drives. Every fixed interior setting has slack.

For a drive increment t write \(X=(I_t-I_0)/t\), using the threshold bits on fresh pulse and blank trials. Repeat independently at the **same R and s** to obtain X′. Compute the target \(T K(R,s)\) below before any driven return data. The one number to compare is
\[
 B_t=\mathbb E[(X-TK)(X'-TK)]
     =\mathbb E_{R,s}\left[\left({F_t(\tau)-F_0(\tau)\over t}-TK\right)^2\right],
\]
where F is the return CDF. A trial product can be negative. Squaring one noisy answer adds variance. Redrawing the setting before the second estimate hides cancellations between settings.

## The blank kernel

Write the static metric as \(-N^2 dt_{\rm chart}^2+dr^2/F_{\rm geo}+r^2d\Omega^2\). Let \(m=-r\,\delta F_{\rm geo}/2,\ n=\delta\log N,\ C=1/(rh)\). Here δ differentiates the source dial, with \(N_0^2=F_{{\rm geo},0}=h\). The prediction \(D=-r^2\delta\ddot r=m=T\) implies \(n=\mathrm{constant}-TC\) by the [rest release identity](three_rims.md). Use this **only to generate predictions**.

Put \(a_R=\operatorname{atanh}R\). On the blank chord of optical length s, let ℓ be optical arclength from the midpoint. The hyperbolic right-triangle formula and its derivative give
\[
 \cosh a={\cosh a_R\cosh\ell\over\cosh(s/2)},\quad
 r=\tanh a,\quad w=(da/d\ell)^2={\tanh^2\ell\over r^2}.
\]
At fixed respondent, the first path variation vanishes by stationarity of optical length. The radial part of the optical metric contributes the radial fraction w times \(mC\). Including the home clock, the change of the half return is
\[
 \delta\tau_{\rm hit}
   = q_R\int_{-s/2}^{s/2} [n(R)-n(r)+w\,m(r)C(r)]\,d\ell .
\]
The blank CDF is \(\sinh^2(s/2)/\sinh^2a_R\). At a fixed threshold its change is minus its proper-time derivative times the shift of the corresponding hit. Thus
\[
 K(R,s)=-{\sinh s\over 2\sinh^2 a_R}
 \int_{-s/2}^{s/2} [(1+w) C(r)-C(R)]\,d\ell .
\]
A common clock origin or lapse normalization drops out. K is strictly negative since C decreases on the band and r is smaller than R inside the chord.

## 2b · Why exact agreement suffices

If \(\liminf_{t\downarrow0} B_t=0\), Fatou's inequality gives zero mean square for the derivative residual. Continuity and full support force equality at every interior setting. In particular the [short-return coefficients](rim_series.md) on every rim have the target derivatives P and J. This uses smooth mixed derivatives at zero span. Their radial derivatives also agree identically. The [static inverse](rim_echo.md) then yields \(m=D=T\) throughout by continuity. No derivative of a noisy data fit enters the zero test. Conversely the target profiles yield zero derivative discrepancy, and \(B_t\to0\) with a common integrable bound on the squared difference quotients.

This predicts extra inward acceleration \(T/r^2\) and \(\eta\,\delta V_{\rm shell}=\pi E[1/q]_u^v\). With the same regional entropy subtraction it implies equality of the [two weighted fixed-volume residuals](shell_readout.md). Absolute stationarity requires a further boundary condition. The test cannot establish a physical entropy ceiling on all variations.

## Controls and resolution

| Home R at s=.09 | Blank rate | Slope per T | Lapse alone per T | Wide η times slope |
|---|---:|---:|---:|---:|
| .30 | .0204888244 | −.0019728509 | −.0019733105 | −.0070046892 |
| .45 | .0079803846 | −.0002075459 | −.0002076061 | −.0007369002 |

The narrow prediction doubles the last column. The calculation uses the independent source integral and no fit to gravity.

* **Same fourth term.** Take \(m=0\), \(n=-2/r-r/(2h)+(3/2)\operatorname{atanh}r\) per T. Then \(D=3-1/h\), giving every target P but a J shortfall \(3r/h^3\). Fitting its equal-weight mean slope at these two settings with gain .999761695 leaves opposite errors of magnitude \(1.07149\,10^{-8}\) per T. Errors below \(5\,10^{-9}\) per normalized slope would resolve the difference with exact remaining inputs. The tests independently integrate the finite perturbed geodesics and vary the clock gauge.
* **Service delay.** On an unchanged metric, adding the predicted \(t\,\delta\tau_{\rm hit}\) in home half-return units as a respondent-dependent wait reproduces the entire first-order signal. For positive T this is an added delay. An independent prompt-return check is essential.
* **Resolution.** The second moment bounds the RMS threshold discrepancy. No uniform bound on the RMS release follows without regularity. Add \(m_{\rm err}=0,\ n_{\rm err}=\nu^{-1/2}\cos(\nu r)\). All threshold errors tend uniformly to zero while the release error \(r^2 h n_{\rm err}'\) has diverging RMS. Even \(m_{\rm err}=\sqrt\nu\sin(\nu r),\ n_{\rm err}=0\) gives uniformly vanishing threshold errors. On a half chord the mass kernel in dr is \(\sqrt w/(rh^2)\), of uniformly bounded variation because w increases from zero and \(r\ge u\). Integrate by parts. These are smooth first variations for each finite ν.

The comparisons are conditional expectations. A finite set of settings, unresolved slopes or a fitted gain does not give the exact premise. No calibrated echo on the scalar source has yet been established on v4.
