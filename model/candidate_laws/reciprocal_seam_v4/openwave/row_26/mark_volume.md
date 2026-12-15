# Weigh the shell on the same deadline trials

**Keep the received tag spacing alongside the yes/no reply.** On a smooth stationary spherical band the same random draws that test [a weighted release](mark_geometry.md#one-optical-test-even-when-the-cone-changes) give the first change of proper shell volume, even when the light cones change. This second test requires stable relative clock gains. The calculations below are [instrument controls](test_mark_volume.py) in supplied metrics.

## 2a · One more score

Use Middle's signed range \(x=\operatorname{atanh} r-\operatorname{atanh} w\), blank \(q=\sqrt{1-r^2}\), two tags, independent uniform respondent, corrected deadline \(\ell=\lambda\Delta\), reply Y and the same draw with total weight \(Z_0\) and interior density ρ as in the release test. Retain all attempts. Give zero to both rim atoms and to addresses outside the **current** radar limits of the two fixed areal rims. At any accepted address record the local tag spacing divided by Middle's emission spacing, relative to the calibrated blank ratio \(q(r)/q(w)\). Call this Z. Put \(W=r^2/q\), \(c_0=q^2/(4r^2)\). Report

\[
 S=\frac{Z_0 W}{\rho}\left(3Z-1-\frac{Y}{c_0\ell^2}\right).
\]

No application of a reciprocal to an estimated probability is needed. Loss, coverage, station keeping and address matching need independent checks. A multiplicative drift at a relay cancels in Y when shared by the local intervals, but biases Z.

## 2b · What the score measures

Use the [radar metric](shell_cone.md), with Middle setting \(N(w)=q(w)\). Let R be the current areal radius. Then \(Z=N/q\), and \(g=\lim_{\ell\to0}\Pr(Y=1)/(c_0\ell^2)=(Nr/(qR))^2\). The proper density per \(4\pi\) is \(NR^2 dx=W Z^3 dr/g\). The excess of its factor \(Z^3/g\) over the limiting score factor is nonnegative by the arithmetic-geometric mean inequality and is exactly

\[
 Z^3/g-(3Z-1-g)
 =\frac{(2g+1-3Z)^2+(4Z-1)(Z-1)^2}{4g}.
\]

At the blank \(Z=g=1\) the gap and its derivative vanish. Take the short-deadline limit with uniform control before varying the drive. For \(b=\delta\log Z, L=\delta\log g\) at fixed address, and \(J=\delta x\) at fixed areal radius, the score slope is

\[
 \frac{\delta V}{4\pi}=\int_u^v W(3b-L)\,dr+[r^2qJ]_u^v .
\]

The endpoint term is automatic because each address limit moves by \(q^2J\). The [two-rim entropy test](shell_readout.md) predicts \(\eta\delta V/(4\pi)=E(1/q_v-1/q_u)/4\), **.432829 and .865657** for the [two limiting pulses](six_marks.md). This one integral does not establish either absolute area balance or a local release profile.

## Finite deadline and clock budget

Suppose on the padded interval \([.249,.501]\) that \(|Z-1|\le z, |g-1|\le d<1\). Bound the gap above by
\(D=((2d+3z)^2+(3+4z)z^2)/(4(1-d))\).
Require a uniform [short-return bound](rim_series.md) \(|\Pr(Y_a=1)/(c_0 a^2)-g|\le B a^2\) at optical deadlines a through \(\ell(1+\gamma)\). For \(0\le\gamma<1\) a deadline error at most \(\gamma\ell\) brackets each event between the two shifted gates. Thus the error in the normalized yes mean is at most
\(e_g=(1+d)\gamma(2+\gamma)+B\ell^2(1+\gamma)^4\).
With absolute error e in Z and j in each radar limit x, the mean score differs from \(V/(4\pi)\) by at most

\[
 .04034(D+3e+e_g)+.436\,j(1+z)^3/(1-d).
\]

Indeed \(\int W dr<.04034\) over the padding and \(d r/dx=q^2\) gives \(W q^2<.218\). Calibrate both limits before drawing the trials. Require true and reported limits inside the padding and exact address matching within that collar. Add the two arm budgets and sampling errors before dividing by drive separation. A derivative also needs control of drive nonlinearity.

**Example.** Set \(\kappa=1+t, N=q e^{t(r-w)}, R=N\sinh y/\kappa\), with \(y=\operatorname{asinh}(\kappa w/q_w)+\kappa x\). The optical space has curvature \(-\kappa^2\). The hyperbolic cosine rule gives normalized gate mean \(g[\sinh(\kappa a/2)/(\kappa a/2)]^2\). For \(|t|\le.001,\ell=.005,\gamma=10^{-5}\), take \(B=.1,z=.00013,d=.001\). The series for \((\cosh(\kappa a)-1)\) gives this B. For d use \(\tanh y>.24,y<.6\) and \(0\le y-\tanh y\le y^3/3\) to bound \(|\partial_\kappa\log(R/N)|\le .6^3/(3\kappa\cdot.24)\). With \(e=10^{-5}, j=10^{-6}\) the per-arm systematic allowance is below \(2.62\times10^{-6}\). Direct integration and the limiting score both give slope **−.02504825**. Freezing the blank address limits instead gives **+.00458555**.

Sampling is expensive. In this example \(Z_0W/\rho<1\) and \(Z_0W/(\rho c_0)<.346\) using \(r^2(1-2r^2)\le1/8,\ 1-2r^2\le q^3\). The raw score lies between \(-.346/\ell^2\) and 3. Expanding its square and dropping the negative cross term bounds its second moment by \(.04034(5+.346\cdot1.01/\ell^2)<566\). For \(10^{14}\) independent trials per arm the two-sided Bernstein allowance per mean is below \(7.05\times10^{-6}\) at 95% simultaneous confidence for two arms. This is a design bound. No such sample was run.

A final control multiplies the blank lapse and radius by the same smooth factor, unity at the three rims. An inverse clock gain at each relay hides the entire change in Z while preserving every gate, although the volume changes. The weighed v4 pulse still needs an independent clock transfer and physical rim survey.
