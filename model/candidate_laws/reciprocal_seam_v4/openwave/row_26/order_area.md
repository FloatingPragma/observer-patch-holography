# A shell survey from one clock, populations and ordered pairs

**C can test the area and mean release predictions separately.** Count the markers at a given radar range. Then ask how often one marker can reach another across two nearby times at that range. The second comparison uses no bearings and no local clocks at the markers. There are spherical metrics with identical populations in every radar bin but different answers to this question.

[Calculation](order_area.py) · [Controls and targets](order_area.json) · [Tests](test_order_area.py) · [Source check](interval_memory.md) · [Weighted entropy balance](shell_readout.md)

## 2a · What C has to record

On the [compact pulse and blank](pulse_curve.md), C marks each event by the last send and first return on C's own calibrated clock. Correct all service delays. Write T for their midpoint and a for half their difference. Count each event once and retain which pairs are causally ordered. The order must represent possible signals, including paths other than those actually used to deliver a report. A [consultation order](diamond_capacity.md) has no such automatic interpretation.

Assume a smooth spherical geometry with regular centre, direct radial signals and no shortcuts. The cones T±a are null, so in these labels the metric is
\[
 ds^2=N^2(-dT^2+da^2)+R^2d\Omega^2 .
\]
N and R may vary in time. On the supplied unit de Sitter blank \(r=\tanh a,\ q=\sqrt{1-r^2},\ N=q,\ R=r\). Centre time zero corresponds to \(m=1/2\). Take \(1/4\le r\le 1/2,\ |T|\le .1\). Even extending T by .01 each way, \(e^{T\pm a}/2\) lies inside (.01,.99) and straddles [.4875,.5125]. The shell is empty at first order. C's radial paths can cross the pulse. They require a common signal geometry through it.

* The mean population per dT da is \(C=4\pi\rho N^2R^2\) for marker intensity ρ per proper four-volume. Use \(c=\delta\log C-\delta\log\rho\). It suffices that the *relative change* in ρ at a given T is common throughout the section. C measures the central change by counting a small central diamond per fourth power of its proper duration, using [flat normalization](../../../../../Lean/Geometry/FlatDiamondNormalization.lean). The absolute density need not be known.
* In narrow bins at \((T-h/2,a)\) and \((T+h/2,a)\), take the fraction \(P_h\) of cross-pairs in causal order. Require independent uniform relative directions in the pair sample, for example via independent Poisson marking with uniform angular coverage. Estimate by total ordered pairs over total eligible pairs on identical trials. Check coverage and losses separately. For fixed positive a,
\[
 P_h={h^2N^2\over4R^2}+o(h^2),\qquad
 p=\lim_{h\downarrow0}\delta\log P_h=2\delta\log(N/R).
\]
Indeed the maximum angular separation is \(hN/R+o(h)\). A ray at fixed a attains this to leading order, and any causal path stays within h in a and has angular speed at most N/R. The fraction of the sphere within angle θ is \(\sin^2(\theta/2)\). Take the bin limit first, with smooth signal fronts and controlled first-variation remainders. Equivalently recover the limiting coefficient on each arm before differencing.

Thus \(A=\delta\log R=(c-p)/4\) and \(B=\delta\log N=(c+p)/4\) at fixed radar labels. This replaces the tracked interior probes of the [flat ball survey](ball_survey.md) by a pair comparison. It needs the full pair order and a population with the stated statistics. A source-dependent change of close-pair correlations can imitate p.

## 2b · Two independent tests

At T=0 the area slope at fixed radar range is \(8\pi r^2 A\). For a shell with fixed **areal** endpoints \(u=1/4,\ v=1/2\), measure
\[
 \mathcal V =
 \pi\int_{\operatorname{atanh}u}^{\operatorname{atanh}v}
 r^2 q(3c-p)\,da -
 \pi\left[{r^3\over q}(c-p)\right]_u^v .
\]
This follows from \(dV=4\pi R^2N\,da\) and \(\delta a=-rA/q^2\) at each end. The second term corrects both moving rims. The blank rest section has zero extrinsic curvature, so a smooth first-order tilt does not change the result. With a matched interior, the individual fixed-volume area slope is \(-2q\,\delta V_{\rm ball}/r\) using the same survey down to the centre. The shell alone tests the **difference** of weighted balances.

For a probe released with zero areal velocity, on its proper clock define \(D=-r^2\delta\ddot R\) at fixed areal r. The geodesic prediction is
\[
 D=r^2\left[B_a+2rB-{r\over q^2}(A_{TT}+rA_a)\right].
\]
To first order \(\ddot R=N^{-2}(R_{TT}-R_a\partial_a\log N)\). The initial radial chart velocity is first order and its cross coefficient vanishes on the static blank. Subtract the blank acceleration **at the same radius**, R, before varying. This gives the displayed expression, with no vacuum equation.

For a weight W of integral one vanishing on the rectangle's boundary, with \(W_T=0\) at the time ends, integration by parts yields
\[
 \langle D\rangle_W=\int\!
 \left[\left(\partial_a{(r^4W/q^2)}-{r^3\over q^2}W_{TT}\right) A
 +\left(2r^3W-\partial_a(r^2W)\right) B\right]\,da\,dT .
\]
Only the weights are differentiated. Take W proportional to \((1-x^2)^2(1-y^2)^2\) with x,y the rescaled a,T in [−1,1]. Uniform absolute errors \(e_c,e_p\) on the limiting log slopes cost at most \(.89 e_c+.64 e_p\) on \(\mathcal V\) and \(26(e_c+e_p)\) on the mean. For the first bound sum the absolute integral and rim weights. For the second use \(r\le1/2,\ q^2\ge3/4,\ \int|W_a|=15/[4(\operatorname{atanh}v-\operatorname{atanh}u)],\ \int|W_{TT}|=10/(\sqrt3\, .1^2)\). Additional sampling, refinement and clock errors require their own bounds.

## Held comparisons and failures

Weigh E by D's velocity correlations or certify the nominal shape from [Inner's interval and independent quadrature](interval_memory.md) on fresh copies. In this paragraph D as an observer is distinct from the release coefficient. Equal enclosing residuals require \(\eta\mathcal V=\pi E[1/q]_u^v\). The inverse-square prediction separately requires \(\eta\langle D\rangle_W=E/4\). Neither enters the survey. The hidden control preserves every incoming single-channel interval entropy slope while changing the energy.

| Pulse | Required η times volume slope | Required η times mean inward coefficient |
|---|---:|---:|
| Wide | 5.43909 | 3.55054 |
| Wide hidden lottery | 9.41369 | 6.14510 |
| Narrow | 10.87817 | 7.10108 |
| Narrow hidden lottery | 18.82739 | 12.29019 |

One common gain requires \(\mathcal V=4\pi[1/q]_u^v\langle D\rangle_W\) and the displayed source ratios at nonzero response. An independently calibrated η is still needed to test strength. The following are synthetic alternatives to check the inference.

1. **All central counts agree.** Let \(H_k=\sinh(ka)/k,\ k=1+t,\ N=q\sqrt{H_1/H_k},\ R=N H_k\). Then \(N^2 R^2\) is unchanged. The optical metric is hyperbolic and the cosine rule gives \(P_h=\sinh^2(kh/2)/\sinh^2(ka)\) for \(0<h<2a\). At h=.02 the blank fractions at u and v are .00150005 and .00030001. The finite log slope exceeds its limit by \(h\coth(h/2)-2\le h^2/6\) by power series. The survey gives \(\mathcal V=-.0713761,\ \langle D\rangle_W=-.0272590\), checked by varying the proper integral and the geodesic independently.
2. **The whole central section agrees.** A metric factor \(\exp(2t r^2(T/.1)^2)\) preserves every causal relation and passes the entire T=0 population check. It gives \(\mathcal V=0,\ \langle D\rangle_W=-2.21973\). A time series matters.
3. **Density can fake area.** A metric factor \(\exp(2t r^2)\) with fixed density and an unchanged geometry with density factor \(\exp(4t r^2)\) have identical clock labels, order and count measures, even on every interval. The latter violates the density calibration and gives a spurious volume slope −.187941.
4. **Positive calibration.** Use \(F=1-R^2-2t/R,\ N=\sqrt F,\ R_a=F\) just on the annulus, matching \(R=u\) at its initial inner label with the interior continuation left free. The survey returns \(4\pi[1/q]_u^v=1.531903\) and 1 as required.

These are conditional tests on the same proposed source, with no count or order response yet identified on v4. A successful mean comparison would test that average only. The common metric, domain of observer agreement, physical entropy balance and absolute strength remain separate premises.

Run .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.order_area at repository root.
