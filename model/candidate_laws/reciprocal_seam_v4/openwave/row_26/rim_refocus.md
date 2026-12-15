# Three source settings suffice to test a moving focus

**With a fixed station table and two independent copies, a point that stays focused at three settings of this linear mixture cannot move between the endpoints.** The result follows from the observed gains and self comparisons. No measurement of a gravitational force is involved.

[Paired release at C12](rim_refocus.json) · [Calculation](rim_refocus.py) · [Direct propagation](test_rim_shift.py) · [Lean identities](PairFlat.lean) · [Original two-radius launches](rim_shift.md)

## 2a · A calibration where the source can reach the detector

Keep the [same registered holders and colours](rim_shift.md), with p=1/6,1/3,1/2 the initial GH odd frequency. Ask the question at cut 1 on the five launch sites ABCDF. Now receive at C at 12. Compare each radius independently on new copies. The reference polarization begins at A. The signal polarization has a calibrated five-component amplitude. Each case uses a **fixed** launch across the three source settings.

For a unit signal at i, phases 0 and −π/2 measure the real and imaginary parts of a complex transfer \(k_i(p)\) from sum-minus-difference counts including misses. The GH mixture is invariant under colour phase changes. Only the matching cross term contributes to the signed mean. With the balanced reference and a normalized signal a the idle mean is \(b=\mathrm{Re}\sum_i k_i a_i\). Reversing the phase at i gives \(b_i\). Thus \(w_i=(b-b_i)/(2b)\). The exercise uses the two calibrated radii .02 and .04 and the same central point. The [direct test](test_rim_shift.py) propagates the entire superposition as a control.

1. **Use the reference setting alone.** For the desired signed weights v choose \(a_i\propto v_i/k_i(1/3)\). This gives the reference points within rounding. The end settings were withheld from this calibration.
2. **Positive control for maintaining focus.** Use all three settings to estimate \(z_i=k'_i/k_i(1/3)\), differentiating in p. Multiply the first amplitudes by \(1+i y_i\), with \(y_A=0\) and \(y_i=(\mathrm{Re}\,z_i-\mathrm{Re}\,z_A)/\mathrm{Im}\,z_i\) for the other four. These denominators are nonzero. Every numerator now has the same fractional slope. The gains still respond, and all normalized weights remain constant since each numerator is affine. This control uses the endpoint readings in its construction.

Normalize each program, round components as in the [original launch](rim_shift.md), then normalize the transmitted amplitude. Keep the same station distances. The self square is \(Q(w,w)=w^TDw\) with D the calibrated squared range matrix.

| Calibration | Maximum absolute self square at p=1/3 | Greatest endpoint failure | Change in reconstructed centre or vertex between endpoints |
|---|---:|---:|---:|
| Reference only | <2 × 10⁻¹² | .09610 | .03406 to .07804 |
| Matched fractional gain | <2 × 10⁻¹² | <2 × 10⁻¹² | <1.1 × 10⁻¹³ |

Under the second calibration every idle mean changes by more than .0009 between the endpoints. Both tetrahedra keep their reference volumes \(4.106\times10^{-6}\) and \(3.284\times10^{-5}\) to the displayed precision. These are ideal sign predictions. The comparison tests detector sensitivity and focus separately.

## Why this happens

Let u and v denote the two endpoint weight vectors and w the midpoint. The unnormalized differences and idle gains are affine in the source mixture. Thus \(w=\lambda u+(1-\lambda)v\) with \(\lambda=b_-/(b_-+b_+)\). All three means are nonzero. The [symmetric product identity](pair_flat.md) gives

\[
 Q(w,w)-\lambda Q(u,u)-(1-\lambda)Q(v,v)
   =2\lambda(1-\lambda)\|\mu(u)-\mu(v)\|^2,\qquad
 \mu(u)=\sum_i u_i X_i .
\]

`PairFlat.mixture` and `three_zero` even work for corrected pair separations of a general symmetric table. The final norm uses Euclidean station squares. For positive gains and absolute self-square errors bounded by e about zero, the displacement is at most \(\sqrt{e/[\lambda(1-\lambda)]}\). Here all mixing weights lie between .492 and .505. This bound requires real error control on each self reading. It is independent of the number of launch alternatives. Two settings alone would permit distinct points.

**2b · Consequence.** This is a restriction on affine mixing, product comparisons and unchanged station distances. It does not exclude source-dependent changes of physical ranges. The [ten-distance test](tetra_ranges.md) asks for those independently. A changing clock or extrinsic curvature can also be invisible to a spatial comparison.
