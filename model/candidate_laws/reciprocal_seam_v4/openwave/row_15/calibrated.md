# Can one contact predict the phase of the signed ten?

**Four local frequencies predict a changing phase against a reference fixed by the launch.** The measured phase costs from count 48 to 52 and from 52 to 56 differ by 2.970 radians around the circle. This excludes a single constant phase slope for this comparison. The reading includes the companion and all coherent returns.

[Calculation](calibrated.py) · [Simulated frequencies](calibrated.json) · [Checks](test_calibrated.py) · [What a fitted reader can do](phase_filter.md) · [Absolute mass criterion](README.md)

## Calibrate at holders 1557804672 and 1557804864

Use the [signed ten on twelve holders](../row_13/escape.md#one-launch-and-one-release), with both vacancies, the companion mobile, zero exterior and parked faces. Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and priorities. These are simulated follow-ups. Each holder counts continuing records since release, including waits.

Prepare N with the upper in triple A or C. On calibration copies ask for lower then colour at sites 4,5 at launch, without resolving the colour name. Each selection succeeds with probability 1/3. At count one measure the probability p of the lower at 5 and, on separate copies, the odd probability o of the exchange including the electric write. Keep every other outcome. The remaining first contacts are disjoint and leave this cut unchanged.

| Selection | Initial cut E in thirds | p | o | Rightward price Δ in radians |
|---|---:|---:|---:|---:|
| N with minority A | −1 | .499761431 | .476432740 | +.074074074 |
| N with minority C | −4 | .499046265 | .547067070 | −.148148148 |

The local price up to a scalar is g(I−S) + Δ P₅, where S exchanges the pair and P₅ asks for the lower at 5. Conservation during the visit gives g = 2go + Δp. By the [two-site rotation](../threshold_readout/rank_price.md), for r = (1−2o)/p and H = √(1+r²/4),

    g = asin(H√p)/H,     Δ = rg.

Use the branch 0 < gH < π/2. Both give g = .785398163. A retained mark of the hop before asking the sign gives o = 1/2 and erases the inferred price contrast.

A hop adds four to E. Allowing a common local detuning b, the two prices must be b + χ[(E+4)²−E²]. Thus χ = (Δ_A−Δ_C)/24 = 1/108 and b = (2Δ_A+Δ_C)/3 is consistent with zero. The prediction uses the registered uniform electric square and exchange with no added detuning on any cut. Applying this form to other stocks and contacts is a hypothesis tested by the later overlap.

## Choose both arms from the preparation

On fresh copies launch the complete N with minority A, denoted by x, with no selection at 4,5. Define the reference by projecting x onto the [24 patterns](../row_13/intact.md#why-the-terminal-geometry-suffices) with central colours, zero middle cut and squared cut sum 12. Retain the [octet](../row_13/octet.md) orthogonal to the two separate colour determinants. Two of the 27 initial patterns qualify and the octet fraction is 2/3, so the projected norm is 2/9. Supply its normalized vector as the reference r, with signs and electric writes fixed by x. Neither arm uses a later terminal amplitude to select this vector.

The signal follows the four registered matchings repeatedly without a monitor. In the reference arm repeat just the fourth matching on sites 5,6, retaining all eleven electric prices. Both central charges are +1 in thirds. The reference's odd weight there is **2/3**. The odd and even components acquire different phases during the hold. At t = 4n counts the exchange factor exp(−2igt) on the odd part returns to one for registered g = π/4. The whole arm then equals exp(−12iχt) r. This alias prevents interpreting the held phase as evidence for the lowest instantaneous price.

Compare the arms with [balanced coherent routing](../row_13/memory.md#compare-amplitudes-at-the-holders) on separate copies at two relative phases. Supply matched clocks, the hold, uncomputed path records and calibrated routing phases. All attempts count. The plus rates are (1 + Re a)/2 and (1 + Im a)/2 where a is the overlap of the held arm with the free arm. The predictor evaluates the two-word rotations analytically using the local calibration, including the held odd phase. The check propagates both arms through the registered blocks. The rates agree within 10⁻¹².

| Count | Real plus | Imaginary plus |
|---:|---:|---:|
| 0 | .611111111 | .500000000 |
| 4 | .509821499 | .489911668 |
| 8 | .499337552 | .499931232 |
| 12 | .499346113 | .500966396 |
| 48 | .500330750 | .500120548 |
| 52 | .500301363 | .500577569 |
| 56 | .500166534 | .498110302 |

Dropping the electric price on both arms gives .497551812 in the real port at 12. At that stop the [vacancy support bound](../row_13/intact.md#why-the-terminal-geometry-suffices) excludes even one vacancy separating neutral charged fragments en route to either reference pattern. This bound does not extend to the late stops. No subtraction of a split amplitude enters the comparison.

The last two relative prices −arg(aₜ₊₄/aₜ) are −.740372 and +2.572775 radians per sweep. The test rejects a constant phase step even allowing the overlap magnitude to change. Several frequencies or a changing internal profile can give this result. The selected stops were explored on the known model and withheld from the local calibration. Any constant per upper or occupied site shifts both arms equally. The experiment gives no separate absolute rest energy for either nine.

## Resolution and replay

At 10⁻⁸ absolute error per conditional training probability, interval inversion bounds |δg| by 1.28 × 10⁻⁸ and |δχ| by 2.97 × 10⁻⁹. Subtract 12χ from both arms. The squared cut sum ranges from 12 to 244 and the maximum number of active contacts is four. Each exchange derivative has norm at most two. The held arm adds one exchange and has zero residual electric cost. Telescoping unitaries therefore bounds the overlap error through 56 by 56(232|δχ| + 10|δg|). Adding 2√2 × 10⁻⁵ for terminal errors of 10⁻⁵ per plus rate gives a total below .000075. The three late magnitudes exceed .0007, so the circular difference of steps changes by at most 4 asin(.000075/.0007) < .43 radians. This budget assumes the stated branch, uniform coefficients and calibrated preparation and apparatus. It gives no achieved sampling or propagation precision.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.calibrated" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_calibrated"
~~~

Omit `--mounted` for the deposited chart.
