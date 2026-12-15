# What would make the whole boundary balance the pulse entropy?

**Two different signal comparisons supply the missing terms in a proposed geometry.** One reads the power along the two radial directions. The other compares signs across directions. A boundary that cuts through the wave distinguishes them. The resulting metric satisfies the complete first-order central volume identity. We constructed the metric to test that identity. No v4 clock or physical ruler has yet selected it.

[Trials and controls](sky_volume.json) · [Computation](sky_volume.py) · [Independent volume calculation](test_sky_volume.py) · [Finite balance in Lean](SkyVolume.lean) · [Pressure and clocks](sky_pressure.md)

## 2a · What C compares

Use the same [signed launches and taps](six_marks.md). Each stop counts pairs of continuing writes on its own guide. C uses an independently chosen stop on each of two guide pairs, including equal stops, both prepared with a common hidden sign. For agreement chance \(p_{ij}\), blank chance \(c_0\) and N sweeps per supplied comparison unit, C obtains
\[
 h_i h_j=2N^2(2p_{ij}-1)/(\pi c_0^2).
\]
The contrast matrix has rank one on the specified release. One nonzero diagonal and its row recover all signed values up to a common sign. That sign cancels from this test. The calculation uses ideal probabilities of the registered path dynamics. There is no measurement of a common time zero across locations.

Use the [source frame, angular averages and reference chart](sky_tensor.md). Write \(r=\tanh\chi,\ y=\cosh\chi,\ q=1/y\). On the static reference section \(m=m_0 y\) the two endpoint labels are \(s_\pm=m_0e^{\pm\chi}\). Thus the directions sample the interval \([s_-,s_+]\). For the outer boundary use \(r=R,\ y=Y\). Suppress the common perturbation in squared launch amplitude.

\[
 \begin{aligned}
 P&=\frac{\pi m}r\int_{s_-}^{s_+}h^2\,ds,&
 J&=\pi\int_{s_-}^{s_+}s h^2\,ds,& rV_r&=P-J/r,\\
 C&=\pi m^2[(1+r)h(s_+)^2+(1-r)h(s_-)^2],&
 U&=\frac{\pi}{2r^2}\left(\int_{s_-}^{s_+}h\,ds\right)^2=2\pi\Phi^2 .
 \end{aligned}
\]

C in the formula denotes endpoint power. U requires the off-diagonal signs. The scalar reading \(\Phi=m\,\mathrm{mean}(h)\) uses the [radial wave correspondence](compact_current.md). Endpoint power can also be reconstructed as \(C=(1-2r^2)P+r\partial_\chi P\) along this section. It uses a centre and radius. [Finite derivatives of directional power alone](sky_derivatives.md) have less information under the homogeneous response rule.

## 2b · Why the exterior test missed a term

Let \(\mathcal V=\delta V|_R/(4\pi b)\) be the proper volume slope at fixed **areal radius**, per unit nonzero gain b. In the reference coframe the outward unit tangent of the static section has components \(y(r,1)\). The reference section has zero extrinsic curvature. Small changes of slicing through this section therefore contribute no bulk term at first order.

First try the exterior rule \((a,b,c,d)=(2b,b,-b,0)\) at every radius. The induced spatial trace, including the change in the coordinate position of the outer rim, gives
\[
 \mathcal V_0=\int_0^{\chi_R} r^2 y(3P-rV_r)\,d\chi-R^3Y P_R .
\]
Direct differentiation using the endpoints gives
\[
 r^2 y(3P-rV_r+C)=(r^3 yP)' +\sinh\chi\ J .
\]
Interchanging integrals now gives, on the **outer** interval,
\[
 \begin{aligned}
 \mathcal A &=\pi\int [Ys-(s^2+m_0^2)/(2m_0)]h^2\,ds,\\
 \mathcal A-\mathcal V_0
 &=\int_0^{\chi_R}r^2 y C\,d\chi
 =\pi m_0\int\sinh^2(\log(s/m_0))h^2\,ds .
 \end{aligned}
\]
The shortfall is positive for a nonzero smooth pulse with support in the interval. It is the **same** at every enclosing radius for fixed \(m_0\). Subtracting two enclosing readings cannot detect it.

## A metric that supplies both terms

In units of \(2b\), add the following first variation to the coframe metric used above,
\[
 \Delta_{00}=2U/3+(C-U)/r^2,\qquad \Delta_{0i}=0,\qquad
 \Delta_{ij}=(U/3)\delta_{ij}.
\]
The radial and angular trace terms sum to \(r^2 y C\) in the integral. The angular part shifts the endpoint by the amount needed to subtract \(R^3Y U_R/3\). Thus
\[
 \boxed{\mathcal V=\mathcal A-R^3Y U_R/3}.
\]
For smooth h the central limit of \((C-U)/r^2\) is \(2\pi m^2[m^2(h'^2+2h h''/3)+2mhh']\). For an enclosing interval containing a compact pulse with zero integral, both additions vanish at the rim. [Pressure](sky_pressure.md) is a separate test. A change of the lapse and shift can preserve this identity on **every** central ball while changing the acceleration on a local clock.

For the conformal scalar, the [central first law with its boundary term](rim_pulse.md) gives \(S=2\pi\mathcal A/(YR)\) and \(C_{\rm W}=(\pi/3)\oint\Phi^2\,dA=2\pi R^2 U_R/3\) to subtract. Using \(dA/dV=2/(YR)\) in the blank,
\[
 \eta\,\delta A|_V+S-C_{\rm W}
   =(1-4\eta b)\frac{2\pi\mathcal V}{YR}.
\]
Here S is the first variation for the sign-averaged preparation, with the stated scalar and vacuum conventions. [SkyVolume.stationary_iff](SkyVolume.lean) verifies the equivalence to \(4\eta b=1\) when \(\mathcal V\ne0\). It assumes the aperture and geometric identities. At two enclosing rims \(\mathcal V=YE-K\) with the same subtraction K, so \(\Delta\mathcal V/\Delta Y=E\). The formal error bound for exact Y is the sum of the two absolute volume errors in normalized units divided by \(|\Delta Y|\).

This is the fixed-volume variation considered in [Jacobson's entanglement equilibrium argument](https://arxiv.org/abs/1505.04753). As in the [OPH finite area comparison](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean), the physical meanings of the area, entropy and stress must be supplied or proved. Constructing the metric from the desired balance cannot by itself discharge that premise. A positive entropy density η fixed by independent [blank comparisons](shell_scale.md) would predict b if physical stationarity holds.

## Numerical checks and a held comparison

The finite guide reconstruction uses a centred cubic B-spline smoothing of the signed samples with unit total weight and zero first moment on the clock grid. Smooth first, then square. This choice differs from the constant power bins in the [exterior calculation](sky_tensor.md). For the centred wide pulse the energies at N=960 and 2560 are 13.45311 and 14.08988. The test integrates the polynomial moments on each knot interval, then uses eight-point Gaussian quadrature between radial knots. An independent test varies the determinant and solves for the shifted boundary numerically.

| Wide pulse, N=960 | R | Original volume | Using endpoint power also at the boundary | With both readings |
|---|---:|---:|---:|---:|
| m₀=.496 | 1/128 | .00001845 | .00003814 | .00002345 |
| m₀=.500 | 1/128 | −.00005018 | −.00009341 | .00002771 |
| m₀=.500 | 1/4 | .43792940 | .44011141 | .44011141 |

The constructed volume agrees with the independently integrated aperture minus the boundary term within \(1.3\,10^{-14}\) across 66 balls. This is numerical consistency. It does not bound physical detector errors or the continuum approximation.

**A comparison that can fail.** Launch two disjoint wide pulses centred at \(1/2\pm1/32\), with equal or opposite relative signs. Calibrate each blank separately (.777151 and .773550). With the same quintic smoothing, both give energy 26.563831 and the same calibrated power at every label. At \(m_0=\sqrt{(15/32)(17/32)}, R=1/16\) the endpoint labels lie at the two centres. The normalized boundary subtraction changes from zero to .00519161. Predicted \(\mathcal V\) changes from .00895954 to .00376793. At 1/4 the enclosing readings agree. An independent volume survey must see this difference in the same normalization. Pooling just the diagonal powers cannot do so.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.sky_volume` from the repository root.
