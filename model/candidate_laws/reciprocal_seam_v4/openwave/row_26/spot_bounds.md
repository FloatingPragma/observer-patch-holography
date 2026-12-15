# How accurately must the nine observers count?

**2a · Observer measurements.** At cut 16 on the [registered marker experiment](spot_metric.md), the sign of the scalar curvature **slope** depends on whether A and F are reported separately. The [fourteen launches](spot_counts.md) suffice to decide this in a finite neighbourhood of the ideal probability table.

| Marker | Absolute error per raw probability | Nine positions, dR/ds | Pooling A with F, dR/ds |
|---|---:|---:|---:|
| 4 | 4 × 10⁻⁹ | (−2.03, −0.27) | (4.48, 5.39) |
| 5 | 10⁻⁸ | (−9.47, −6.86) | (0.25, 1.86) |

Each calibrated squared launch norm may also err by 10⁻⁸ in absolute units. Both source settings use the same launch norms. Pooling adds the two raw probability intervals, including both errors. No independence assumption is needed. These are sufficient bounds relative to [the numerical prediction](spot_counts.json). They include any rounding or model error that affects those inputs. They do not establish that an experiment has collected counts to this accuracy.

## Finite inversion

Use the recorded settings, the stated polynomial family and a complete position readout with probabilities summing to one per launch. For each outcome, interpolate the fourteen products of frequency and squared launch norm. Divide by the polynomial interpolating those norms. At the central launch this gives linear filters for the probability \(p\), gradient \(p_i\) and Hessian \(p_{ij}\) for given norms. The two calibrated GH settings are exactly \(s=1/3\pm1/12\). Affinity in this source label gives the centre by averaging and the derivative by six times the difference. A label reversal changes the slope sign and preserves the central scalar.

For the immersion \(2\sqrt p\), write \(g=\sum dp\,dp^T/p\), \(H=p''/p-dp\,dp^T/(2p^2)\), \(T_i=\sum p_i H\), with sums over outcomes. Let \(B(X,Y)\) polarize \(B(X,X)=g:\operatorname{cof}(X)\). In three dimensions twice this quadratic form divided by \(\det g\) equals the square of the trace of \(g^{-1}X\) minus the trace of its square. Subtracting the tangent projection in the Gauss equation therefore gives

\[
  R=\frac{2}{\det g}\left(\sum p B(H,H)-\sum_{ij}g^{ij}B(T_i,T_j)\right).
\]

The implementation uses mixed minors. Their symmetric part is \(B\), and contraction with the symmetric inverse removes the antisymmetric part. This avoids subtracting large diagonal squares. A fixed nonsingular linear frame and a symmetric quadratic coordinate change reduce interval widths. The latter adds a common combination of first derivatives to each spatial Hessian, which projects out. Floating point proposes these changes only. Arb checks invertibility and carries both the values and their source derivatives at 128-bit precision through the entire probability box, including positivity and \(\det g>0\).

**2b · Scope.** The sign change is a property of the information available to the detector. A physical proper ball and its calibration would require additional evidence. The [source comparison](source_bounds.md) uses a different metric.

[Certificate](spot_bounds.json) · [Calculation](spot_bounds.py) · [Checks](test_spot_bounds.py)
