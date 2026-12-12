# Can two absent contacts save energy together?

**Yes, in the c5 optical energy account.** The 243 separated pairs lower the joint energy relative to the sum of the individual changes. An independent reconstruction from local electric and face variances resolves the effect. Switching which contact is absent at 59 makes the effect stronger on 40 exterior contacts and weaker on 41. A regular two-dimensional continuation predicts a separation law quite different from the [one-dimensional channel](CHANNEL.md).

[Setup and replay](README.md) · [Two energy calculations](interaction.py) · [Results](interaction.json) · [Local variance records](counts.json) · [Lean identities](Interaction.lean)

## What the observers compare

Use the [Level 1 charts](README.md) with neutral upper singles and zero mean fields. Choose one contact \(i\) at 59 and one of the 81 disjoint exterior contacts \(j\). On four separate copies prepare c5 for the chart with both contacts missing, with each alone missing, and with neither missing. These copies are new preparations. Observers compare
\[
 U_{ij}=H_{ij}+H_{\varnothing}-H_i-H_j.
\]
Arbitrary additive calibrations specific to either contact cancel. A cost unique to switching both contacts together need not cancel. Here \(H\) is the expectation of the conserved field quadratic divided by twice the action unit \(\kappa=18\). Equivalently it is the c5 oscillator Hamiltonian in action units. The charge preparation is the same in every arm. The model omits the cost of operating the external apparatus.

### Reconstruct the conserved quantity locally

For each enrolled seam measure \(E\). For each face measure the raw flux \(\Phi\) and the signed sum \(J=C_f^TE\) around its boundary, on separate copies. The step has \(\Phi'=\Phi-hJ\), with \(h=1/3\). Stationarity of the raw flux second moment fixes the symmetrized cross term, \(2h\langle\Phi J\rangle_{\rm sym}=h^2\langle J^2\rangle\). Hence
\[
 H=\frac{1}{2\kappa}\left[
 \sum_e\langle E_e^2\rangle+
 \sum_f\frac{\langle\Phi_f^2\rangle-\tfrac{h^2}{2}\langle J_f^2\rangle}{A_f}
 \right].
\]
The [independent counts](counts.py) use the covariance matrix square root on each chart and verify stationarity of the raw readings. For the two largest opposite changes found by the survey, the direct count intervals are

| Exterior contact | \(U_{Yj}\) | \(U_{Cj}\) | \(U_{Yj}-U_{Cj}\) |
|---|---:|---:|---:|
| 72–75 | −0.006012 to −0.005458 | −0.001342 to −0.000788 | −0.005224 to −0.004116 |
| 60–63 | −0.000571 to −0.000016 | −0.005490 to −0.004935 | +0.004364 to +0.005473 |

These are post-survey checks. Each chart uses independently simulated Gaussian quadrature records with \(N=2^{44}\) virtual copies per setting. The zero-mean sample second moment divided by its true value follows \(\chi^2_N/N\). A Chernoff bound using its moment generating function \((1-2s)^{-N/2}\) for the unscaled sum bounds either tail beyond \(2\sqrt{t/N}+2t/N\) by \(e^{-t}\). With \(t=\log(2\cdot4096/0.01)\), the 2,560 readings have joint coverage at least 99%. Absolute errors are added before differencing the four copies. This envelope covers counting noise in the specified model. The preparation of c5, the choice of the conserved quadratic and the matching of energy units across charts are supplied.

## Predict the sign from the intact chart

Work on the nonuniform modes in coordinates weighted by the square root of face area. Put \(M=A^{-1/2}C_f^TC_f A^{-1/2}\). Closing a seam imposes orthogonality to \(p=A^{-1/2}C_f^T e_i\). A disjoint seam imposes a second orthogonality to \(q=A^{-1/2}C_f^T e_j\), and \(p^Tq=0\) because the faces are disjoint. Restricted stiffness and area give exactly the merged chart. One may normalize both vectors.

The [specified vacuum](../../../../SPEC.md#declared-construction) has
\[
 H=\tfrac12\operatorname{tr}\sqrt{M(1-M/36)}
\]
on each chart, applying the polynomial to the stiffness **after** restricting. To evaluate the four-term difference, use
\(\int_0^\infty\log(1+a^2/s^2)\,ds=\pi a\) for \(a\ge0\), obtained by integration by parts. Put \(u=18(\sqrt{1+s^2/9}-1)\). Then
\[
 s^2+M(1-M/36)=(M+u)(36+u-M)/36.
\]
Both factors are positive for \(s>0\) since \(0\le M\le9\). For either factor \(T\), let \(a=p^TT^{-1}p,\ b=q^TT^{-1}q,\ z=p^TT^{-1}q\). Completing \(p,q\) to an orthonormal basis and taking the Schur complement gives
\[
 \frac{\det T_{\{p,q\}^\perp}\,\det T}
 {\det T_{p^\perp}\,\det T_{q^\perp}}
 =\frac{ab-z^2}{ab}.
\]
Indeed, the quotient of a restricted determinant by the full one is the complementary minor of the inverse. Thus the four charts reduce to one intact-chart transfer calculation,
\[
 U_{ij}=\frac1{2\pi}\int_0^\infty
   \sum_{T=M+u,\ 36+u-M}\log\!\left(1-\frac{z^2}{ab}\right)ds\le0.
\]
A strict decrease follows whenever either cross reading is nonzero on an interval. This sign does not imply monotonicity with distance. It also cannot force the difference of two such interactions to keep one sign when the inner closure switches. The replay verifies the formula against the direct spectral sum for all 243 pairs to \(10^{-10}\). The [finite Lean proof](Interaction.lean) checks the scalar resolvent conditions, sign of the determinant ratio's logarithm, positive quadratures, stationarity reconstruction and subtraction identities. The matrix reduction, integral and asymptotics here are analytic arguments.

## How fast does the interaction fall?

Take parallel missing seams, separated along their common dual edge direction by \(R\) regular face spacings, on the translation-invariant triangular face continuation. The two marks are separated by at least two spacings. For the low factor the self reading tends to \(1/3\) at zero frequency. In the Fourier integral each of the three equal directions contributes one third of the trace \(w/w=1\). The long-wave symbol is \(w(k)=3|k|^2/2+O(|k|^4)\) in Cartesian axes. Writing \(\xi=sR\sqrt{2/3}\), the leading Green function for the low factor is \(\sqrt3 K_0(\xi)/(6\pi)\). The cross reading takes a second difference along that axis,
\[
 z=-\frac{\sqrt3}{6\pi R^2}(\xi^2 K_0(\xi)+\xi K_1(\xi))+o(R^{-2}).
\]
Here \(K_\nu\) denotes the decaying modified Bessel function. The normalization includes the triangular cell area \(\sqrt3/2\).

For control of the limit, the [quadrature](interaction.py) integrates one reciprocal coordinate exactly. With the remaining angle \(\theta\) on \([0,\pi]\), set
\[
 a_0=4+4\sin^2(\theta/2)+u,\quad D=\sqrt{a_0^2-16\cos^2(\theta/2)},\quad
 t=\frac{4\cos(\theta/2)e^{i\theta/2}}{a_0+D}.
\]
The Green coefficient is \(\int\operatorname{Re}(t^R)\,d\theta/(\pi D)\) by the geometric Fourier series of a shifted cosine denominator. Replace \(t^R\) by \(-t^{R-1}(1-t)^2\) for the cross reading. For \(s\le1\), \(D\) is comparable to \(\rho=\sqrt{s^2+\theta^2}\), \(|1-t|\le C\rho\) and \(|t|\le e^{-c\rho}\) for some positive \(C,c\), by expansion at zero and compactness elsewhere. Scaling both variables by \(R\) bounds \(R^2z\) by a polynomial in \(Rs\) times a decaying exponential. Its limit is the second derivative given above, also obtained by inverting the continuum quadratic symbol with the Gaussian integral. Taking the next difference introduces another \(1-t\) and gives the same domination for \(R^3\Delta z\). For \(s\ge1\), and for the entire high factor, \(|t|\) is uniformly below one and decays as \(O(1/s)\). The high factor replaces \(a_0\) by \(32-4\sin^2(\theta/2)+u\) and negates the numerator of \(t\). These tails are exponentially small in \(R\) after normalization by the self readings. The self readings are bounded below by \(2/(9+u)\) and \(2/(36+u)\), respectively, for the unnormalized seam differences.

Expanding the logarithm and applying these bounds gives
\[
 U(R)=-\frac{C_5}{R^5}+o(R^{-5}),\quad
 U(R+1)-U(R)=\frac{5C_5}{R^6}+o(R^{-6}),\qquad
 C_5=\frac{369\sqrt{3/2}}{4096\pi}.
\]
For the second limit, if \(R^2z\) has scaling function \(f(\xi)\), the extra factor \(t-1\) gives \(-2f+\xi f'\) for the scaled next difference. Integration by parts of \(2f(-2f+\xi f')\) produces the factor five. To evaluate \(C_5\), the integral of \((\xi^2K_0+\xi K_1)^2\) is \(123\pi^2/512\). The mixed term follows by parts from \(K_0'=-K_1\). For the square terms use
\[
 \int_0^\infty x^{m-1}K_\nu(x)^2dx
 =2^{m-3}\frac{\Gamma(m/2)^2\Gamma(m/2+\nu)\Gamma(m/2-\nu)}{\Gamma(m)}.
\]
For \(m>2|\nu|\) this follows by inserting the two integrals \(K_\nu(x)=\frac12(x/2)^\nu\int_0^\infty v^{-1-\nu}e^{-v-x^2/(4v)}dv\), integrating \(x\), then using the sum and ratio of the remaining two variables.

| \(R\) | \(-R^5U(R)\) | Energy gain divided by \(R^{-5}-(R+1)^{-5}\) |
|---:|---:|---:|
| 4 | 0.04358467 | 0.04519321 |
| 16 | 0.03566844 | 0.03583285 |
| 64 | 0.03516275 | 0.03517758 |
| 128 | 0.03513221 | 0.03513642 |
| Prediction | 0.03512062 | 0.03512062 |

The nearest direction in this comparison saves energy. A real force would require an operation that lets the missing contact move, a measured reaction and a common work convention across the preparations. The registered enrollment is sealed. In particular this spectral energy difference does not by itself appear as a phase between independently prepared charts. Observers can compare their **local variances** without postulating such a phase.
