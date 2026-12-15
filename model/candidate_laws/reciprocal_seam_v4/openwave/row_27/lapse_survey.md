# Can a clock change alone account for the area deficit?

**Yes for the enclosing entropy balances. Two successive clock ratios distinguish this explanation from the predicted inverse-square exterior.** A positive compact pulse admits a synthetic control with unchanged optical geometry which passes all three balances and the end-to-end clock comparison. At the inner rim it predicts an outward correction to free fall.

[Control values](lapse_survey.json) · [Calculation](lapse_survey.py) · [Independent checks](test_lapse_survey.py) · [Weighted crossings](../row_26/rim_balance.md) · [Three physical rims](../row_26/three_rims.md)

## 2a · Add one receiving clock

Inner sends two tagged pulses to Outer. Middle also times their passage, using matched copies if necessary. Take \(u,w,v=1/4,3/8,1/2\) in unit horizon lengths. Require fixed **areal** radii, repeated direct routes in the same stationary spherical geometry, calibrated relative clock rates, stable delays and independent source preparation. The radial flights fit the [one-way window](pulse_window.md). On each adjacent band \([a,b]\), Z is the arrival interval divided by the emission interval in proper units. Then \(Z=N_b/N_a\). Origins cancel, and stable raw rate factors cancel in changes of log Z. For the finite test calibrate their levels too.

On the same bands take the [spatial observation](../row_26/spatial_band.md)
\(J=\int\cot\theta\,d\Phi\) from one oblique track. This needs angular coverage. Independently measured proper shell volumes can instead supply \(dV/(4\pi r^3)\) integrated between the rims. These comparisons do not assume an acceleration. The physical survey, calibrated clocks, area coefficient η and transfer of the [source preparation](../row_26/compact_current.md) to them remain open on v4.

## 2b · A finite discriminator

Keep the unit de Sitter optical metric \(d\chi^2+\sinh^2\chi\,d\Omega^2\) fixed, allowing a common constant choice of time unit. Multiply the spacetime metric by any positive stationary spherical factor. This changes proper rulers as well as clock rates. It preserves optical paths between fixed optical positions. Fixed areal observers can move in the optical chart.

Write \(y=\tanh^2(\chi/2)\). Since \(r/N\) is proportional to \(\sinh\chi\) and \(dJ=d\chi/\sinh\chi\),
\[
 e^{2J}=y_b/y_a,\qquad K=\frac{b}{aZ}e^{-J}=\frac{1-y_a}{1-y_b},
 \qquad y_a=\frac{K-1}{Ke^{2J}-1}.
\]
**Both determinations of \(y_w\) must agree.** For the control \(N^2=F=1-r^2-2\epsilon/r\) with \(\epsilon=10^{-4}\), they give .037414 and .037721. Even allowing \(10^{-5}\) absolute error per J and log Z, the first is below .03745 and the second above .03769. For \(K>1,J>0\) both inferred endpoints decrease in each input, so the two opposite corners suffice. This is a finite synthetic comparison, independent of the derivative argument below.

## The sharp first-order timing gap

Let \(q=\sqrt{1-r^2}\), \(x=1/q\), \(n=\delta\log N\) at fixed areal r and \(z_{ab}=n_b-n_a\). Fixed optical geometry implies
\[
 \delta J_{ab}=q_a n_a-q_b n_b .
\]
Indeed \(dJ=d\log(\sinh\chi)/\cosh\chi\) with \(1/\cosh\chi=q\) at reference. Set \(\lambda=(x_w-x_u)/(x_v-x_u)\). Eliminate the common clock normalization to get
\[
 \lambda z_{wv}-(1-\lambda)z_{uw}
 =(1-\lambda)x_u\,\delta J_{uw}-\lambda x_v\,\delta J_{wv}.
\]
Take \(T=E/(4\eta)>0\) from the independently weighed pulse. With the spatial targets \(\delta J_{ab}=T[r/q-q/r]_a^b\) and clock targets \(z_{ab}=T[{-1}/(rq^2)]_a^b\), the right side exceeds the left by **1.159780855 T**. Increasing the inner J slope or decreasing the outer one only widens the gap. At those spatial targets at least one clock must miss by this much. No local entropy signs enter. With uniform derivative errors e on clocks and f on J, the residual error is at most \(e+x_w f\), before source and rim uncertainties.

## Why the area alone can pass

Take the metric multiplier \(e^{2t\psi(\rho)}\) on the reference static chart, so \(r=e^{t\psi}\rho\). Write \(F=(dr/d\ell)^2\) for proper radial length ℓ. The [unit change](turn_clock.md) gives at fixed r
\[
 n=\psi/q^2,\quad m=-r\delta F/2=-r^2 q^3(\psi/q)',\quad
 D=-r^2\delta(d^2r/d\tau_{\rm body}^2)=r^2(1-2r^2)\psi'+2r^3\psi .
\]
Use the entire family with \(m=T\) throughout the band,
\[
 \psi=Cq+T(1/r-2r),\quad
 D=Cr^3/q-T(1-2r^2).
\]
The [weighted crossing survey](../row_26/rim_balance.md) gives \(N^2\) area and \(N^3\) volume weights. Adjusting the boundary to hold proper volume gives \(\delta A|_V=-2q\,\delta V|_r/r\), with
\[
 \delta V|_r/(4\pi)=3\int_0^r \rho^2\psi(\rho)\,d\rho/q(\rho)-r^3\psi(r)/q(r).
\]
Smoothly continue the collar inward and adjust one core amplitude to set this expression at u to \(T[x(u)-N_0/E]\), where \(N_0\) is the pulse's integrated normal energy. Its derivative is \(m r/q^3\), so it agrees at every enclosing rim in the band. This yields \(\eta\delta A|_V=-2\pi(E-qN_0)/r<0\), the required negative entropy compensation for both widths. A smooth continuation beyond v can leave a larger survey rim untouched. The core was adjusted explicitly to demonstrate ambiguity. This calculation allows the boundary to move for the fixed-volume comparison. It does not assert that fixed optical markers enclose unchanged proper volumes or that the compact preparation supports full rim-to-rim coverage.

With \(C/T=2(1/u-1/v)/(x_v-x_u)=32.81244146\ldots\) the end-to-end clock agrees. The two adjacent errors are exactly opposite and attain the bound. But \(D/T\) at the three radii is −.34549, 1.14781, 4.23607. Requiring \(D=T\) at two distinct radii would require two distinct constants \(C/T=2(q/r)^3\). With the extra boosted sign of [three rims](../row_26/three_rims.md), \(m=T\) forces \(D\ge T\). Then \(C/T\ge2(q_u/u)^3\) and even the single end-to-end log interval slope overshoots by at least \(10.16407 T\). These controls exclude a fixed optical description under the stated comparisons. They do not by themselves select an exterior field equation.
