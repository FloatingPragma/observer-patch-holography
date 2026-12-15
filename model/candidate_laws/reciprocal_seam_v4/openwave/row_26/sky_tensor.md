# Can repeated readings at two radii force an inverse square?

**Conditionally, yes.** C's two sign measurements determine an energy. If clocks and rulers respond by the same rotation-covariant linear rule for the angular power throughout the enclosing exterior, three independent checks of constancy on two enclosing rims fix the entire exterior response up to one multiplier. This includes the clock contribution to attraction. The zero multiplier passes all three checks. Independent physical geometry, a positive gain and its normalization are still needed.

[Sign comparisons](sky_tensor.json) · [Calculation](sky_tensor.py) · [Metric and rank checks](test_sky_tensor.py) · [Finite elimination in Lean](SkyTensor.lean) · [Test inside the source](sky_volume.md)

## 2a · What the taps can compare

C uses the [E and D paths](six_marks.md) with one stop per pair and two continuing records per sweep at the taps. The shared schedule assigns \(s_i=1/8+i/N\) to count \(2i\). On independent pairs prepared with a common hidden sign let \(p_{ii}\) be the chance of agreement, \(c_0\) the separately measured blank chance. Define

\[
 h_i^2=\frac{2N^2(2p_{ii}-1)}{\pi c_0^2}.
\]

Use the supplied unit de Sitter reference \(m^{-2}(-dm^2+d\mathbf X^2)\) with the marked centre at \(\mathbf X=0\). In the source frame draw a uniform direction \(\nu\), sample at the nearest label to \(s=m-\nu\cdot\mathbf X\), and average \(I=2\pi m^2 h^2(s)\) with weights \(1,\nu,\nu\otimes\nu\) to obtain \(P,\mathbf V,Q\). The labels and angular menu are calibrated choices. C can assemble this comparison after receiving the reports. A coordinate label m supplies no universal observer clock.

On a sphere \(w=|\mathbf X|/m\) enclosing the pulse in delay, write \(L,E,H=\pi\int (1,s,s^2)h^2(s)\,ds\) and \(\mu=mL\). Uniform cosine gives

\[
 P=\mu/w,\qquad V_r=(\mu-E)/w^2,\qquad
 Q_{rr}=(\mu-2E+H/m)/w^3,\quad Q_{\perp}=(P-Q_{rr})/2.
\]

Thus \(wP-w^2V_r=E\). The first angular moment restores the clock weight lost by pooling signs. This calculation uses the moment of the direction, with no multiplication by the requested energy. For piecewise constant nearest-mark bins the second moment H includes the within-bin correction \(L/(12N^2)\).

Across 36 prescribed comparisons at \(N=960\), stops 96 through 672, the inferred E agrees with the sign sum to within \(2\,10^{-14}\) in numerical arithmetic. The wide, narrow and two displaced launches give respectively 13.81219, 25.56284, 12.94893 and 14.67546. Translating the wide pulse gives a ratio 17/15. The [separate aperture reconstruction](six_marks.md) checks the same moments. These are expectations for the prepared v4 paths. The field-energy interpretation requires the [calibrated limit](mark_limit.md).

## 2b · What would force the exterior shape

Take a first variation in squared launch amplitude from the blank. Assume an instantaneous angular integral with constant coefficients in the source coframe \((dm/m,d\mathbf X/m)\), linear in I. Allow the clock, radial and tangential rulers and mixed term to respond independently. Rotations fixing each \(\nu\) leave one scalar, the vector along \(\nu\), and the two symmetric tensors spanned by the identity and \(\nu\otimes\nu\). Hence the most general variation in this class is

\[
 \delta g_{00}=2aP,\quad \delta g_{0i}=cV_i,\quad
 \delta g_{ij}=2bP\delta_{ij}+2dQ_{ij}.
\]

This assumes the source frame is identified and transported between observers. It excludes derivatives, new delay weights, a separate radial input and coherent products between directions. Rotation symmetry alone does not select the class. The [label-weighted alternative](sky_clock.md) can be stationary with unequal clock and ruler gains.

**Independent comparison.** Find the same areal radius r from the physical area \(4\pi r^2\) on each run. Inner and Outer compare the fractional changes \(\theta_\pm\) of neighbouring light bundle areas per calibrated null parameter, with tangents \(U\pm e\) for a unit observer U and unit radial vector e. Spherical symmetry gives \(F=|\nabla r|^2=-r^2\theta_+\theta_-/4\). Define \(M=-r\,\delta F/2\) at fixed r. This is the blank-subtracted spherical mass in geometric units, as in [Hayward's spherical energy](https://arxiv.org/abs/gr-qc/9408002). The comparison asks only whether M changes on the same rim. It does not require equal readings on different rims.

Put \(u=\log m\). To first order \(r=w+\epsilon\rho\) with \(\rho=w(bP+dQ_\perp)\). Substitute \(w=r-\epsilon\rho\) in the coframe \((du,dw+w\,du)\) and invert the radial block. The result is

\[
 M=Lm[(a-2b-d)r^2+b+c+2d]-(c+3d)E+dH/m .
\]

Call the bracket \(S(r)\). Equal readings at distinct positive labels x,y require \(Lxy S(r)=dH\). A third label there forces \(S(r)=d=0\) for a nonzero pulse with \(L,H>0\). One repeat at a different radius then gives \(c=-b,\ a=2b\), and **\(M=bE\) everywhere in the enclosing band**. [SkyTensor.five](SkyTensor.lean) checks this implication, including transfer to other pulses with the same gains.

Three independent differences are minimal to determine the ratios of four unrestricted coefficients. The test design uses labels .45, .50, .55 at 1/4 and .50, .55 at 1/2. The unused early comparison at 1/2 and both at 3/8 test transfer. With exact source moments the largest inverse row sum for solving the deviations \(a-2b,c+b,d\) is below 9.07, so a maximum absolute error e per **difference** costs at most \(9.07e\) in each coefficient. A nonzero quadrupole can pass the first two labels at every radius and miss the third at 3/8 by .245 to .517 in the test units. These are conditioning checks with constructed responses. The five physical expansion measurements remain open.

## From shape to release, clocks and light

For these ratios change the coordinate label to \(U'=u-\epsilon b\mu/r\). In \((U',r)\) the variation of the radial block is
\[
 bE\begin{pmatrix}2/r&1/r^2\\1/r^2&0\end{pmatrix}.
\]
Its determinant stays −1 to first order. Removing the static cross term gives squared lapse and inverse radial coefficient both equal to \(1-r^2-2\epsilon bE/r\), up to constant clock normalization. A geodesic released at rest therefore has **\(\delta(d^2r/d\tau^2)=-bE/r^2\)** on its own proper clock. The [oblique flight](../row_27/cone_ray.md) would change the combined bend Φ+β−α by .39763057 bE radians and excess round-trip interval by .03749087 bE in its specified calibration. This uses common free fall and light propagation in the reconstructed geometry.

No mass profile or field equation entered the exterior elimination. Choosing \(b=1\) in a numerical conditioning check fixes a unit only. The [whole-volume result](sky_volume.md) constrains \(4\eta b\) with additional interior terms if physical entropy stationarity holds. The [independent area calibration](shell_scale.md), physical probes and transfer beyond the prepared spherical source still require evidence.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.sky_tensor` from the repository root.
