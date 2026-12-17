# The source on six light cones

At the [nine crossings](crossed_beams.json), an initially collimated light beam tests a different quantity from the colour signs. **The signed source predicts a modular comparison of −.00256571 per unit background solid angle.** Three cuts on each cone suffice. They remove all dependence on the stress between the extrapolated tip and the prepared part of the ray. A bound on generalized entropy would turn this into a prediction of the light response without using the Einstein equation. The physical bound, reference saturation and calibration of the same areas remain open.

[Calculation](beam_link.py) · [Results](beam_link.json) · [Independent tests](test_beam_link.py) · [Finite implications](BeamLink.lean)

## 2a · Which signs carry the source?

Use release `20261203-electric-seams-v1`, seed 2026120202, [run level202-r13952](../../openwave/slice202/receipts/level202-r13952/manifest.json), manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies placements. The [fifth-write trigger](../../openwave/row_26/two_tails.md) is pair 24 of group 4077605815, homes 1359201950 and 1359201945. Use the field-zero frame throughout. On two prepared colour paths E and D take the [deposited local X and Y signs](../../openwave/row_26/harmonic_stress.json) through sweep four, two continuing records per sweep, including waits. These use sites 10 through 13 on 24 holders per path. The short taps reproduce the interior response at sites 1538 through 1541 of the [longer guide](../../openwave/row_26/null_beam.md) through that lag since neither end can contribute. All new numbers reprocess simulated follow-up records. The event chart, pulse primitives and independent direction limit are supplied.

Take the first arm minus the second for the right derivatives in squared drive. Use increasing delay \(t\) and the positive \(x\) axis of the fifth-write frame. In flat field units the three profiles are \(l,(1-l^2)/2,(1+l^2)/2\), with signs \(+,+,-\), where \(l=t-t_*-x\). The signs of the physical displacements remain hidden. The covariance slope is \(-q(l-l')^2/2\) for strength \(q\). The rest tips estimate \(q\) by dividing their flat contrast by \(-2R^2\). This fixes a prediction from two settings. The six cone integrals below use the tap responses directly and share the source preparation.

## How the modular comparison becomes local

On each of the six [central rays](crossed_beams.py) extrapolate to \(t=0\) in the flat field chart. This just labels a cone. A spatial unit vector \(n\) labels a generator with tangent \((1,n)\). Use the three cuts \(a-h,a,a+h\) on a cap about the chosen direction. Here \(h=t_*/8\), \(t_*=.5138000163\), and \(a\) is the middle crossing. Hold the cut fixed outside the angular cap. Use smooth approximations at the angular seam with a controlled limit.

For the flat conformal vacuum, [Casini, Testé and Torroba, equation 3.26](https://arxiv.org/pdf/1703.10656#page=16) give the contribution to the variation of the modular generator \(K\) per solid angle. Multiply by the cut radius \(t\) to get
\[
 t\,\delta K(t)=2\pi\int_0^t u^3(t-u)\delta T_{nn}(u)\,du.
\]
Take the endpoint sum minus twice the middle, denoted \(\Delta^2\). The kernel \(t-u\) becomes \(\max(0,h-|u-a|)\). The unchanged angles drop out. An angular average divides by the cap solid angle. Require the same algebra and edge convention on all cuts. In particular a scalar boundary term proportional to the coincident change cancels on the moving part because the signed squares vanish there. An edge contribution from the angular seam would require separate control.

Three values of each quadratic profile determine its restriction to a generator. For a profile \(F\) the integrand uses \(F'^2-(F^2)''/6\). Sum with the three signs. The code integrates this quadratic stress against the localized kernel exactly up to floating precision. Five equally spaced azimuths and three Gaussian nodes in the polar cosine integrate angular polynomials of degree at most four. The azimuth sum removes the nonconstant Fourier terms. The surviving even transverse powers leave polynomials in the polar cosine. The widest aperture stays inside \(|m-1/2|+|\mathbf r|<.198264\). The tap stencil and interpolation raise this to at most .200949, inside the prepared quarter-delay band.

For this particular preparation \(\delta T_{nn}=q(1-n_x)^2\). The positive rays have zero central response. The negative rays have \(4q\). The radial moment is \(h^2a^3+h^4a/2\). The difference of the two mean stresses for caps of cosine \(c\) is \(-4q(1+c)/2\). Difference the three middle times with weights \(1,-2,1\) and divide by \(t_*\). This gives
\[
 {\cal M}=-48\pi q h^4(1+c)/2.
\]

| Cap cosine | From the rest tips | From the six sets of profile comparisons |
| --- | ---: | ---: |
| 1, narrow limit | −.002565710295105 | −.002565710295102 |
| 4095/4096 | −.002565397098048 | −.002565397098044 |
| 1023/1024 | −.002564457506875 | −.002564457506875 |

**Controls.** Zeroing the imaginary contact kills the reading. Changing only the first profile by adding \(20y(t-x)\) preserves every central reading but gives −.00283250 on the widest cap. This added solution changes the coincident response too. The control compares bulk integrals only. Independent numerical integration of the six full cones allows arbitrary linear stress on the unobserved early segments and gives the same localized answers on the prepared part.

**Resolution.** Assume a quadratic profile on each ray, exact settings and absolute errors at most \(e\) at all three samples of each profile. Quadratic interpolation bounds errors of value, derivative and second derivative by \(A=5e/4,\ B=5e/h,\ C=4e/h^2\). Here the corresponding true magnitudes are at most 1, 2 and 4. In the expression \((2F'^2-FF'')/3\), the three signed terms cost at most \(2B(4+B)+4A+(1+A)C\) together. Summing absolute weights gives at most .000091 on the modular comparison for \(e=10^{-6}\). This is a sufficient tolerance. No achieved counting precision is assumed.

## A single two-sided path on the conditional field

The [thermal construction](../../openwave/row_26/thermal_curve.md) supplies the following extension under its free-field and algebra hypotheses. Choose smooth compact Cauchy extensions of the three profiles, agreeing with them throughout the prepared diamond. Enclose the finitely many bounded flat cones and their regions in a larger flat diamond. Each smooth shift costs finite relative entropy there by the [ball formula](../../openwave/row_26/current_ball.md). The larger diamond needs its own cost, with no use of the smaller diamond's numerical bound.

Construct the two-sided Gaussian path there. For each fixed faithful cut algebra with the required oscillator exhaustion, restriction contracts both the squared modular norm of each shift difference and the relative entropy to vacuum. Hence the softened coherent costs converge to the intended costs on each cut and the entropy remainder is \(o(|s|)\) for signed drive \(s\). With the common vacuum subtraction the entropy slope on every fixed cut is the signed sum of those costs. Use the cone formula and the stated edge convention for the smooth shifts. The localized sum above loses all dependence on the choice of extension. Take derivatives before sharp-aperture or narrow limits. This proves a field comparison under the given hypotheses. The original sign tapes supply neither the large diamond nor actual control of this path on the discrete law.

## 2b · Which comparison would prove an area response?

In the unit de Sitter reference the cone has proper area one per unit solid angle since the radius \(t\) cancels the conformal factor \(1/t\). Its generator parameter is \(-1/t\). The two endpoint weights \((a-h)/(2a)\) and \((a+h)/(2a)\) interpolate the middle parameter. For generalized entropy \(G=S+\eta\,{\rm Area}\), with positive independently calibrated \(\eta\), test on each triple
\[
 F=(a-h)G_- -2aG_0+(a+h)G_+\leq0 .
\]
Use consistent angular normalization, matched cuts and errors controlling any motion of the reference or boundary. If the bound holds through an admitted differentiable two-sided change, with equality on the blank, \(F'(0)=0\). This is the local maximum argument of [the stationarity theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean). It has different physical hypotheses here. In the narrow limit the area variation equals the log area variation. Combining the six triples predicts
\[
 \eta B=-{\cal M}=.0025657103 ,
\]
where \(B\) is the crossed optical comparison. A residual below \(b\) in each normalized \(F'(0)/t_*\) costs at most \(8b\). Common area gain and independent affine launch errors cancel at the central crossings. Finite apertures can sample different points, so this cancellation requires a limit or an error bound. A frozen ruler gives zero and fails the predicted response. No optical or volume data enter the source calculation.

**Can the signs test this inequality alone?** No. The bound and its saturation on physical cuts are hypotheses. A separate sufficient test of the *slope* is possible on a finite register. Let \(p_r\) be the blank frequencies of a complete word carrying the matter entropy derivative on fixed positive support. Let \(z_r\) be the conditional mean area in entropy units measured independently on blanks. If the conditional means remain stable to first order, the generalized slope is \(\sum_r p'_r(z_r-\log p_r)\). A constant bracket forces zero. This requires a compatible geometric calibration and a stability theorem or a bound on \(\sum_r p_r z'_r\). Choosing the area from the frequencies would assume the answer. The [binary detector experiment](../../openwave/row_26/area_counts.md) explains the analogous calibration on three different regions.

**Sign reversal at a prepared midpoint.** Mix the two driven arms at weights \(1/2+z\) and \(1/2-z\). At fixed positive drive \(s\), the midpoint is a mixture of excited preparations. For an affine secant with endpoint values \(A,B\leq0\), one only has \(|A-B|\leq-(A+B)\). The bound permits \(-s(2+2z)\), which saturates at zero drive and has scaled bias derivative −2 for every positive drive. An \(o(s)\) midpoint deficit would suffice in this affine class. A nonlinear matter entropy needs its own control. Reversing the signs on a non-vacuum mixture cannot by itself verify the premise.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m "$m.beam_link" | cmp - "$d/beam_link.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_beam_link.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/BeamLink.lean")
~~~
