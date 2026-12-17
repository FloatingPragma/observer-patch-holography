# An inside-out scalar comparison from a section and two signed depths

**2a · Held measurement.** For pilots 0 and 1, counts on the section with zero Y mean plus separately measured depth labels predict eight readings at nonzero Y. All eight agree with the held return costs. Reversing the second depth makes a resolved difference in all four comparisons. The section here is a family of programmes with two varying sign means and one local clock. Identifying it with the regular face patch of the OPH sphere remains a separate requirement.

[Registration and clock](README.md) · [Protocol](PLAN.md) · [Generator](plane.py) · [Counts](plane.json) · [Checks](test_return.py) · [First passage](SCALAR.md)

## What is on the section?

D stores two pilot visit lists. Replacing each elementary symmetric turn of a word by three forward visits in the same order implements its complex conjugate up to a common phase. This reverses the Y sign and leaves X and Z unchanged. It is another forward programme with its own cost. A fresh choice of original with probability $(1+h)/2$ and conjugate otherwise scales the mean Y component by $h$. Take $h=0,1/2,1$ at the first pilot and $\pm h$ at the other. The two Y means at full setting are separately measured on fresh copies. All offsets here are signed *settings*. No free radial motion of a probe is inferred.

The [two-word return](README.md#a-return-measurement-with-no-bearing-setting) is bilinear in the two sign vectors plus a constant. For independent fresh choices of the two words it therefore uses their means. This applies to a self comparison as well. Replaying a shared hidden choice for both halves of a self comparison would give a different answer. With $c_{ii}$ the randomized self return we now use it directly as the local stopping trigger. This divides each disagreement probability by four relative to the sharp detector and each hit fraction by two. Give two of four equal choices to the forward branch and one to each backward branch. The mean step is then $q(1-Z)/16$. Use the initial no-tick gate and divide the mean cost by 16.

On the section take three independent measurements
$$
 a_i=8 c_{ii}^{0},\qquad a_j=8 c_{jj}^{0},\qquad b=8 c_{ij}^{0}.
$$
The first two give one minus each squared in-section radius. The third gives one minus the in-section inner product. At signed depths $x,y$ the two predictions are
$$
 M=b-\sqrt{(a_i-x^2)(a_j-y^2)}\cosh t,\qquad
 K_\pm=\frac1{M\mp xy}.
$$
This requires both positions in the ball and $M>|xy|$. It follows by inserting just the additional component into the dot product and the lapse. No off-section return counts or fitted scalar parameters enter the prediction. The depth labels are $x=h u_Y$, $y=h v_Y$ from the separate calibration. A general reconstruction would have to identify which such labels an observer is entitled to use.

| Fair services | $h$ | Section forecast $K_+,K_-$ | New waits $K_+,K_-$ | Forecast odd quotient | Observed odd quotient |
|---:|---:|---:|---:|---:|---:|
| 0 | 1/2 | 1.276687, 1.118440 | 1.276687, 1.118440 | 1.427897 | 1.42790 ± .00563 |
| 0 | 1 | 1.214744, .789566 | 1.214745, .789566 | .959120 | .95912 ± .00120 |
| 1 | 1/2 | 1.546004, 1.319864 | 1.546005, 1.319865 | 2.040514 | 2.04052 ± .01426 |
| 1 | 1 | 1.354436, .846299 | 1.354437, .846299 | 1.146258 | 1.14626 ± .00261 |

The measured quotient is $(K_+-K_-)/(2xy)$. Its exact prediction is $K_+K_-$ by subtraction. The forecast column uses **only** the in-section counts and labels. Multiplying the two held answers is a dependent algebraic check. Predictions and observations in the table are estimates, with full intervals in [the analysis](plane.py). Maximum half-widths are .000045 for individual off-section forecasts and .000920 for held costs. Take seed 202612171615 and $2^{44}$ grouped trials per histogram. Charges and phases are propagated by the native visits, then the repeated draws use the exact programme probabilities up to numerical rounding. Use the [same bounded count and cost intervals](SCALAR.md#finite-measurement). The local hit sum is truncated after 1536 terms with return probability above .03. Across the two waiting experiments and the depth measurements fewer than 200 intervals give a total sampling exception below $400e^{-32}$. Calibration errors in treating these settings as physical lengths or durations are outside the intervals.

## 2b · Two channels at zero depth

In the population law let $x,y$ approach zero. The quotient tends to $K_0^2$, and the single-normal derivative at zero vanishes when the other point lies in the section. The finite values are different. For one service the plane prediction is $K_0=1.604912$ and the wait record gives $1.604914\pm.000919$. The normal limit is $2.575743$ while the measured finite quotient at half setting is $2.04052\pm.01426$. A single finite offset would give a biased normal calibration.

In the [static chart](README.md#written-clock-and-pair-geometry) the section $u_Y=0$ is totally geodesic by reflection. At zero depth the unit normal derivative is $a^{-1}\partial_{u_Y}$ where $a$ is the radius. With the usual free scalar normalization, the separated plane and proper-normal kernels are
$$
 C_{00}=\frac{K_0}{8\pi^2a^2},\qquad C_{01}=C_{10}=0,\qquad
 C_{11}=\frac{K_0^2}{8\pi^2a^4}.
$$
There is a constructive open domain for the probability identities. The two first-index rotations in [the analyzer library](../blind_gate.py) generate the signed coordinate axes from a polar preparation. Independent mixtures produce every vector in the open octahedron $|u_X|+|u_Y|+|u_Z|<1$. The same randomized self return therefore gives both signs of the normal on an open tube around the section. A fresh dyadic success test using fair bits gives a dense set of additive service durations. The simulation tested the named words and fair service only.

To compare this with the OPH regular patch use the dimensionless coordinates $\eta=-e^{-t}/s$, $\mathbf x=-\eta u$ with $s=\sqrt{1-|u|^2}$. Then
$$
 ds^2_{\rm spacetime}=\frac{a^2}{\eta^2}(-d\eta^2+d\mathbf x^2),\qquad
 2(1-Z)=\frac{|\mathbf x-\mathbf x'|^2-(\eta-\eta')^2}{\eta\eta'} .
$$
After removing conformal weights 1 and 2 at each argument the plane kernels are $1/(4\pi^2 L^2)$ and $1/(2\pi^2 L^4)$, where $L^2=|\Delta\mathbf x|^2-\Delta\eta^2>0$. In the regular planar Gaussian comparison with $C_3=1/(4\pi L)$ these are exactly $4C_3^2$ and $128\pi^2 C_3^4$. Wick contraction gives them for $\sqrt2:\!\phi^2\!:$ and $(4\pi/\sqrt3):\!\phi^4\!:$, including a zero mixed kernel. These are precisely the spacelike normalizations in [`thm:normal-translation`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex). This matches both kernels on an open spacelike set in the mathematical instrument family. The [existing finite hexagon estimate](../../../../radial/continuum/README.md) explains what clock, reference and angular information that use of the theorem requires.

### A conditional continuation that reduces the remaining field question

Suppose **independent ordered measurements** of those two surface channels exist. After the pullback assume their difference kernels are tempered, translation invariant and have Fourier support in the same closed forward cone as the reference, in the same convention for frequency. Assume they give these spacelike comparisons on an open set. Then the full ordered two-point distributions coincide. The reason is spectral uniqueness. Convolve the distributional difference in the displacement with a smooth compact test of sufficiently small support. The result vanishes on a smaller open set. Along any future timelike line it is a continuous boundary value of a holomorphic function in the lower half-plane with the $e^{-ipx}$ convention. This follows by multiplying the forward-supported transform by the rapidly decreasing transform of the test and the imaginary-time damping factor. A line through the open set has a zero boundary interval. Schwarz reflection there and the identity theorem give zero along the entire line. Propagating the open set successively along two such full lines reaches any displacement, since any vector is a difference of future timelike vectors. Removing the smoothing proves the statement component by component.

With the further joint Gaussian limit and independent smeared channel access, [`prop:seam-diamond` and `prop:seam-fold`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex) apply on the corresponding conformally mapped diamonds. This is a reduction of the required input. The present record is a joint query at D. It supplies neither two local ordered observables nor the forward spectrum or Gaussianity. Many completions of a real separated mean are possible in their absence. In particular the causal orientation and a quantum commutator cannot be read from the symmetric waiting time alone.

## Replay

From the RER root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.returnpair
for trial in experiment read waiting plane
do
    .venv/bin/python -B -W error -m "$p.$trial"
done
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return"
~~~
