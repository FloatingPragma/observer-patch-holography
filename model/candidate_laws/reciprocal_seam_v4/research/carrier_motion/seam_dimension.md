# How one negative correlation puts an upper bound on dimension

**2b · Shared space.** L and R compare flights between the same five effective scalar settings in [the range experiment](seam_ranges.md). Those ranges require at least three Euclidean directions. One more comparison on the same regular limiting field excludes every dimension above three **if** identical translated scalar probes have continuous, homogeneous, isotropic spatial covariance and range is flight time in common units. The observers need no fit of spectral weights or particle mass.

**2a · Field readings.** At one pair on the plane, compare the ordered correlations of the same temporally filtered square on a blank preparation. Divide the real cross reading by the local variance. The regular limit gives between −.205242 and −.205238. The four-dimensional lower bound is −2/15. The separate finite control below uses the local electric comparisons and supplies a test of the measurement procedure.

[Proof, N.143](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=348) · [Signed inputs](seam_dimension_signs.json) · [Reader and exact bounds](seam_dimension.py) · [Results](seam_dimension.json) · [Independent checks](test_seam_dimension.py) · [Finite inequalities](SeamDimension.lean)

## Why the sign and magnitude decide the question

Take any candidate with four or more spatial directions. Restrict its normalized covariance to a four-plane through the pair. Translation invariance and positivity make it a positive mixture of plane waves. One can first multiply by a broad Gaussian, Fourier transform the integrable product and then let the width increase. Isotropy allows averaging each plane wave over every direction. If \(x\) denotes wave number times separation, each average is

\[
 f(x)=\frac2\pi\int_{-1}^1\sqrt{1-u^2}\cos(xu)\,du
     =\sum_{j\ge0}\frac{(-x^2/4)^j}{j!(j+1)!}.
\]

The sum through \(j=7\) is a lower bound up to five by the alternating tail. Its Bernstein coefficients in \(x^2/25\) are all above −.131181. Beyond five use \(xf''+3f'+xf=0\). The derivative of \(f^2+(f')^2\) is \(-6(f')^2/x\). The seventh and eighth truncations at five bound this envelope below .01758, strictly under \(4/225\). Therefore every average is at least −2/15. The threshold holds at **every** separation. The [Lean file](SeamDimension.lean) checks the polynomial bound, envelope algebra, tail implication and positive finite weighting. The series and limit steps are analytic arguments.

## How to get the comparison from a surface history

Use the flight separation of the pair as unit. Convolve three unit-mass boxes of width four and modulate at \(s=9/2\). Keep both phase components and their relative order. In the [regular scalar limit](seam_drive.md) each leg contributes the planar angular average \(J_0\) at unit range. At total frequency \(E\), multiplying the two legs gives separated weight \(\int_0^E J_0(r)J_0(E-r)\,dr=\sin E\). This follows by squaring the Laplace transform \(1/\sqrt{1+t^2}\). The coincident weight is \(E\). With \(H(E)=[\sin(2(E-s))/(2(E-s))]^6\), compare

\[
 C=\frac{\int_0^\infty H(E)\sin E\,dE}{\int_0^\infty E H(E)\,dE}.
\]

For the convolution \(B\) of six centred unit boxes, the full-line integrals are \(\pi B(1/4)\sin(s)/2\) and \(\pi B(0)s/2\). Bound the removed absolute tails by \(1/(320s^5)\) and \(1/(1280s^4)\). The reader uses rational bounds throughout this step. At \(s=3/2\) it gives .62790 to .62862. The [two surface channels](plane_motion.md) give an actual three-dimensional extension of the first comparison. Together with the flight lower bound, this proves exactly three in the specified class.

The [local difference construction](seam_window.md) can subtract a triangular average of half-width \(R\) from each leg before taking the square. Each weight then includes \((1-\operatorname{sinc}^2(Rr/2))^2\). Integrating the loss for both legs costs at most \(4\pi/R\) at fixed total frequency. At 128 the correlation is below −.1795. Take the reference limit for the isotropy claim. A filter acting separately on the two legs may distinguish the original plane.

## A finite measurement and a failure control

The [simulated sign generator](seam_dimension_signs.py) uses a 96 by 96 regular periodic patch, calibrated phases and two disjoint star pairs. L uses 85 lags on its own marks with box width 29 writes and R uses 100 with width 34. Both use six-neighbour differences, first a triangular time subtraction and then the two polarities of the ordered electric displacement. For normalized leg correlation \(c\), the means are \(g\exp(-1\pm c)\) with common unit phase \(g\). Half the principal log ratio gives \(c\) since \(|\operatorname{Im} c|\le1\). Combine \(c^2\) with the six-box weights at angular frequency 18 divided by the box width.

| Signed comparison | L | R |
| --- | ---: | ---: |
| Filtered square | −.19352 | −.19676 |
| One third frequency | .63545 | .64985 |
| Discard the temporal phase of each leg | −.01390 | −.01243 |
| Use just one leg | −.19100 | −.24734 |

The supplied error is \(10^{-8}\) per real component of a sign mean. The moduli exceed .135, so the log ratio divided by two costs less than \(1.1\,10^{-7}\). Allow \(2.5\,10^{-7}\) on both numerator and denominator after squaring and weighting. The square intervals are [−.19354, −.19350] and [−.19678, −.19673]. These are simulated expectations under a resolution assumption.

The R single-leg value even violates the three-dimensional bound \(\sin x/x\ge-1/4\) (split at four). The choice of identical scalar readout matters. The finite torus has no continuous rotation assumption. Additional directions invisible to these probes, directional response, spatial curvature outside the flat regime and an anisotropic extension can evade the theorem. Establishing the same comparisons on the [registered irregular contact](seam_ruler.md) is a separate step.
