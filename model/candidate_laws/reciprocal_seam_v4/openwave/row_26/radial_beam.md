# Can two rays decide the inverse square?

**Yes on a restricted class.** Inner launches toward Outer at two angles. At each setting compare the change of landing azimuth with one weighted measurement of proper volume. If the difference from the predicted release changes sign at most once, two exact agreements force that prediction throughout the band. A smooth example with two changes of sign passes both tests and fails a third.

[Control values](radial_beam.json) · [Weights](radial_beam.py) · [Independent ray integration](test_radial_beam.py) · [Finite proof](TwoAngles.lean) · [More general profiles](angle_completeness.md)

## 2b · Two launches on one static spherical band

Use the [same stationary exterior, clock convention and unit de Sitter reference](optical_balance.md). The source, areal radii u and v, launch frame, orientations and rest section must be matched across drive and reference. Write \(q^2=1-r^2\), \(m=-r\delta F/2\), \(D=-r^2\delta(d^2r/d\tau^2)\). The released probe uses its own proper clock τ. Choose M in advance from the energy and coupling, with those instruments independent of the rays. The entropy prediction is \(M=E/(4\eta)\).

For each of two launch sines \(0<s_1<s_2<1\), compare the landing azimuth change δΦ and the [proper-volume moment](band_optics.md). Let \(b=us/q_u,\ c(r)=\sqrt{1-b^2q^2/r^2}\), \(G(r)=\int_r^v dx/(x^2 c(x)^3)\), \(g=G/(r^2q^2)\). The observed residual at that angle is
\[
 R=\delta\Phi/b+\int_u^v [2G/q^4-1/(r^3q^2c)]m\,dr-M\int_u^v g\,dr
 =\int_u^v g(D-M)\,dr .
\]
Measuring the volume distribution once allows both weightings. If an independent physical theorem gives the spatial profile m, it also supplies the two moments. The second equality follows by differentiating the light path [at fixed launch angle](band_optics.md).

**Proof for two launch angles.** Put \(\rho=g_2/g_1=G_2/G_1\) on \(u\le r<v\). This is the weighted tail mean of \((c_1/c_2)^3\), which strictly decreases because \(q^2/r^2\) does. Therefore ρ strictly decreases. Write \(d=D-M\). If d has one sign, one vanishing R suffices. For one sign change choose a separating radius and let a be ρ there. Then \((\rho-a)d\) has one sign, so
\[
 \int g_1|\rho-a|\,|d|\,dr=|R_2-aR_1|\le |R_2|+|a||R_1|.
\]
If both are zero, continuity forces \(D=M\) on the entire band. The [finite version](TwoAngles.lean) checks the linear combination and stability for weighted samples. Include calibration and discretization errors. The estimate is weakest near the separating radius. The sign restriction needs independent justification. It cannot be inferred from two agreements. [More angles](angle_completeness.md) give a separate exact proof under a larger class of assumptions.

## A deliberate false positive

Take \(u=1/4,v=1/2\), unit M and \(m=1\) on every control. All entries are derivatives, with the reference subtracted. The table gives the target azimuth response in radians and the residual divided by \(\int g\) for two wrong release profiles.

| Launch sine | Target δΦ | Linear error | Quadratic error |
|---:|---:|---:|---:|
| .5 | 1.21863724 | 0 | 0 |
| .875 | 2.96070220 | −.00767543 | 0 |
| .98 | 4.45046198 | −.01664066 | +.00020341 |

The linear error is \(d=r-.30682504\). For the quadratic use \(d=r^2-.64285796r+.10064885\). Coefficients are rounded here. The first uses the mean radius for the first launch, the second cancels the first two means exactly by construction. Both arise from smooth lapse changes by adding \(\int d(r)\,dr/(r^2q^2)\) to the target log-lapse response. Tests integrate the altered null paths directly. The last launch is held out. These controls show why one launch cannot decide the one-crossing class and two cannot decide the two-crossing class.

## One extra comparison on the same path

A beam-width ratio provides an independent check without sweeping the launch angle to zero. Vary the launch by equal small angles within and perpendicular to the ray plane. Compare their transverse spreads on an orthonormal screen at reception. Allow for incidence on a tilted screen. The change of log ratio, plane over perpendicular, is L. Use a common axis calibration across preparations. Put
\[
 z=rc,\quad P=\frac{(z-z_u)(z_v-z)}{(1+b^2)z(z_v-z_u)},\qquad
 H=\frac{\delta(K_t-K_r)}{6q^2}
\]
in the [optical curvature convention](optical_balance.md). Then
\[
 L/b^2=6\int_u^v P H\,dr/r .
\]
Indeed the two transverse optical sectional curvatures differ by \(\sin^2\theta(K_t-K_r)\) in perpendicular-minus-plane order. On the blank \(\sin\theta=bq/r\) and either Jacobi solution with initial slope one is \(\sinh\ell\) in optical length. The linearized separation equation weights the difference by \(\sinh\ell\,\sinh(\ell_v-\ell)/\sinh\ell_v\). Substituting \(d\ell=dr/(q^2c)\) and \(\ell=\operatorname{atanh}z-\operatorname{atanh}z_u\) gives the result. Changes of impact parameter and flight length cancel in the difference on the isotropic blank.

For one additional positive-weight mean take \(\lambda=1/(z_u z_v)\) and
\[
 g_*=\frac{P'+r(P+\lambda)/q^2}{r^3},\qquad
 k_*=\frac{P+\lambda}{r^2 q^4} - \frac{1-2r^2}{q^2}g_* .
\]
Because \(P'\ge-1/(z_v c_u)\) and \(r\lambda/q^2>1/(z_v c_u)\), the weight is positive. Multiply the [optical derivative identity](band_optics.md) for U by \(P/q\), integrate by parts and add λ times the endpoint rate \(n(v)-n(u)\). The endpoint term vanishes since P is zero on the two rims. This yields
\[
 \int_u^v g_*D\,dr=L/b^2+\lambda[n(v)-n(u)]+\int_u^v k_*m\,dr .
\]
The rate can use either the two local clock intervals or the incidence angles of that very ray. With calibrated radii and angles the endpoint method thus gives two different weighted means from the same band. The [checks](test_radial_beam.py) use the independent formula \(\cos\theta_u\cos\theta_v\, b\partial_b\Phi/\sin\Phi\) for the spread ratio. They vary the incoming inclination and the orientation of the plane, including the change of b at fixed local launch.

At launch sine .5 from 1/4 to 1/2 the target gives L=.236114. The [isotropic control](optical_balance.md) has the same spatial response and the same relative rate. It gives L=0 and δΦ=.975976. Errors in L and the endpoint rate cost at most 2.061 and .326 times the respective absolute errors in the normalized second mean on this band, before spatial and launch uncertainties. The [receipt](radial_beam.json) gives the factors on four bands. These are analytic tests of the instruments. Establishing those measurements on the entropy source is open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.radial_beam` from the repository root.
