# Can a whole charged pair store a local exchange energy?

**At formation every unread strict pair has a definite exchange sign. After one free field step its local interference depends on the neighbouring faces.** Even without the rest of the sphere, the two six-corner faces predict a smaller contrast than the 36- and 18-corner faces. The test distinguishes two charged preparations with identical sharp charge and field readings.

[Prediction](pattern.py) · [Checks](test_pattern.py) · [Five authenticated formations](../field_anchor/README.md) · [Law and apparatus](../../../SPEC.md#declared-construction)

## What the two observers can ask

Use the same five appointments of `20261203-electric-seams-v1` at Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies geometry and formation loads. On **fresh copies**, keep both possible placements of the charge unread. The sharp archive would destroy this comparison. The five first owners were selected using sharp outcomes on other copies.

The two owners jointly have charge −e and one single each. For each collar, the strict write puts the two placements on opposite amplitudes. The two corresponding electric readings differ by three thirds of e. Use S for the full exchange on their seam, including the electric change that goes with moving the charge. A connected plus/minus test of S gives minus with certainty. A local sign on the lower component of the first owner gives plus with certainty. Every sharp stock and electric probability agrees between these settings. An incoherent mixture of the two placements gives equal signs. These predictions follow by applying the [registered exchange](../../../electric.py) directly to each term of the native repair.

On a commissioned contact with generator J(I−S)/2 and J positive, the sign change would lower the mean contact energy by J. The electric quadratic has the same expectation before and after the sign change. This is a same-inventory contrast. It requires the contact generator. The native free field step has no such J term.

## Leave the field free for one comparison

Use the [declared field step and vacuum](../../../SPEC.md#declared-construction) on the enrolled sphere with h = 1/3 and κ = 18. Leave the material quiet, with no booked turn or pointer read. On separate final copies vary a relative phase of the two placements before the connected test. Define V as the maximum minus minimum of the minus probability over phase. Equivalently, measure both quadratures of the exchange expectation and take their joint amplitude. The largest energy difference between opposite phase settings under the contact generator is JV. The measurements below are predictions for this commissioned detector.

| Observers | Face corners | V at formation | V after one step, enclosed |
|---|---|---:|---:|
| 1360041109 and 1360041142 | 6, 6 | 1 | 0.9799915–0.9893653 |
| 1553735749 and 1553735757 | 6, 6 | 1 | 0.9799915–0.9893653 |
| 1553752664 and 1553752688 | 6, 6 | 1 | 0.9799915–0.9893653 |
| 1610475689 and 1610475734 | 36, 18 | 1 | 0.9901588–0.9973307 |
| 1610482534 and 1610482540 | 6, 12 | 1 | 0.9827738–0.9920134 |

The first and fourth contacts both recorded −3 thirds at formation on the sharp acquisition. A fixed local contrast after the wait fails even on those two matched signs. Errors below 0.00039 on each inferred V suffice to preserve the strict ordering. The bounds describe unknown geometry outside the observed rims. They contain no sampling errors.

## Why the remote boundary cannot reverse the comparison

The two arms differ by an electric translation of size d = ±3 along seam s. The final exchange undoes that translation. The magnetic factor of the free step commutes with this translation. In the electric factor the difference of the two squared readings is 2dEₛ + d². Up to a constant phase, the recombined signal is therefore the characteristic function of the incoming Eₛ at hd/κ. For a Gaussian field with the declared vacuum covariance, possibly with a common displacement,

\[
 V=\exp[-\operatorname{Var}(E_s)/(2\kappa^2)].
\]

A constant reading offset changes the fringe phase. The same holds for a fixed linear term in the electric factor. The result assumes coherent translation on the common field, a fixed central preparation and no separately retained which-placement record. A sharp placement read instead gives V = 0.

Let L = C A⁻¹ Cᵀ for the oriented face boundary C and corner areas A. In a positive mode of eigenvalue x the step has angle 2 arcsin(√x/6) and oscillator frequency Ω = √(x(1−x/36)). The [vacuum quadratures](../dressed_charge/PATH_CLOCK.md) give electric variance κx/(2Ω). Central readings are fixed. Thus

\[
 V=\exp[-f(L)_{ss}/(4\kappa)],\qquad
 f(x)=\sqrt{x/(1-x/36)}.
\]

The [spherical corner identity](https://github.com/muellerberndt/large-defect-collider/blob/047d071d5065353ab8fcea2ae3984f9623d6a732/science/sphere_field/NOTES.md#L165) bounds the spectrum by [0,9]. The function is concave there since its second derivative has the sign of x−9 in the interior. The spectral weights at s sum to one with mean m = Lₛₛ = 6/K₁ + 6/K₂ for the two distinct faces. The chord and Jensen bounds give

\[
 \frac{4m^2}{27}\le (f(L)_{ss})^2\le\frac{m}{1-m/36}.
\]

At m = 2 the lower bound is 16/27, strictly above the upper bound 36/71 at m = 1/2. No fit or extrapolation of the exterior enters the separation. A seam with zero face incidence would instead retain full visibility under this step.

## What a 511 keV calibration would mean

Setting J to 511 keV prices an imposed exchange instrument. Its two-copy prediction at formation follows from adding the two contacts. The visibility test measures real sensitivity to the prepared phase and to free field evolution. A sign operation on its own leaves the free field energy unchanged. Identifying a rest energy still requires an independently calibrated release on the same localized excitation, with the contact and its energy supply accounted for. This excludes constant local exchange contrast after release on these apertures. It leaves open a wider measurement that also collects the outgoing field.

From the research repository root, after checking the [formation receipt](../field_anchor/README.md), run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.pattern_anchor.pattern
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_02.pattern_anchor.test_pattern
```
