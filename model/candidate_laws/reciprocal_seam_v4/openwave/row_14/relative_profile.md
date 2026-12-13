# Which charges are closer in the same positive nine?

**Positive pairs are closer together than opposite pairs at every integer cutoff from one through eight links.** This holds in the mean on tagged P attempts at count 52 or 64, for every coherent choice of the three P launch directions. The negative report lies farther from the seven-charge centre in mean squared distance. A stricter regional selection can reverse a profile comparison.

[Recorded pair counts](relative_profile.json) · [Calculation](relative_profile.py) · [Integer certificates](test_relative_profile.py) · [Original two-age detector](two_ages.md) · [Boundary mode comparison](../threshold_readout/end_probe.md)

## Remove the displacement one event at a time

Use the same twelve holders from 1557806156 to 1557806862 on Level 202, radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These simulated follow-ups use the [signed ten](../row_13/escape.md), zero exterior and parked faces. At 52 or 64 continuing local counts use the unchanged [P detector](two_ages.md). Keep the final companion address coherent. Among the first ten positions each P pass has nine occupied sites. Electric differences give six +1, one −3 and three zeros in thirds. Two zeros are occupied.

On each pass count pairs at each separation d = 1,…,9 links. Write L_d for two positives and U_d for opposite signs. Each pass has 15 like and six unlike pairs. Misses score zero. Use the same events for both counts. With A the pass probability, divide each per-attempt mean by A to report per-pass comparisons. At every cutoff b = 1,…,8,

    mean per pass of Σ_{d≤b} (L_d/15 − U_d/6) > .002.

The same inequality holds without the colour test on known P launches with the same occupancy and companion condition. Thus the ordering of the two distance distributions survives removing the colour filter. It applies to all increasing functions of distance by summing their successive increments.

For a radius comparison let c be the unweighted mean of the seven charged positions. Write V for the variance of the six positive positions and y for the negative position minus the positive mean. The means of d² within the two pair sets on one pass are 12V/5 and V+y². Relative to c the negative squared radius is 36y²/49 and the mean positive one is V+y²/49. Consequently

    r₋² − mean r₊² = (5/7)(mean unlike d² − mean like d²).

After averaging, this difference exceeds **1.129 link² at 52 and 1.823 link² at 64**. Individual layouts can differ. All these readings use the enrolled path as the distance ruler.

## A score independent of the centre

Take any origin a, for example the fifth occupied position. With qᵢ in thirds, compute on each pass

    Q(k) = |Σᵢ qᵢ exp(ik(xᵢ−a))/3|²
         = 1 + (2/9) Σ_d (L_d − 3U_d)(cos(kd) − 1).

The square comes before averaging. The charge sum is 3 and the sum of squares is 15, which gives the constant term using Σ(L_d−3U_d) = −3. Translating the entire pattern or changing a only changes a common phase. A single +3 placed at the centre gives Q = 1 at every pitch. Signed constituents allow Q above one. For example, the coefficient of −k² near zero is Σ d²(L_d−3U_d)/9. Its mean on tagged P is between −24.31 and −9.03 link².

A second reference keeps the seven charged sites of each pass, permuting the negative uniformly among them **after** selection. Each pair then contributes −1/7 in expectation in place of its signed product. Even this reference gives Q ≥ 1. Denote the measured mean minus this reference by Δ. Use the earlier π/6 cosine pitch and its second harmonic, in radians per link.

| Selection on P inputs, either age | Mean Q(π/6) | Δ(π/6) | Mean Q(π/3) | Δ(π/3) |
|---|---:|---:|---:|---:|
| Tagged nine | 1.86–2.54 | .150 to .825 | 1.52–1.68 | −.205 to −.040 |
| Same aperture before colour test | 1.82–2.38 | .110 to .670 | 1.55–1.72 | −.170 to −.002 |
| Tagged and one weak report in each occupied triple | 1.20–1.62 | −.520 to −.110 | 1.50–1.64 | −.210 to −.080 |

The tighter aperture reverses the broad comparison. Moreover, even the full curve depends only on the nine pair sums. The 2,520 P layouts give 840 electric patterns and 296 distinct autocorrelations. On this finite list the latter distinguish charged patterns up to translation and reversal. They cannot locate the neutral uppers among the zeros.

## Certification and scope

The replay recomputes the calibrated projector and matches the deposited pass banks. Each lag count uses the three P basis launches and their six equal real or imaginary pairings, rounded in units of 10⁻¹⁰. For a per-pass lower bound b on score S, test positivity of the **per-attempt** Hermitian form S − b A by integer leading minors. Reverse the sign for upper bounds. The test brackets √3 between 1.732050 and 1.732051 for the first pitch. The inequalities survive mixtures of launches and the two ages because each holds before division by the positive pass rate.

There is also a continuous bound on all three selections. Set t = (1−cos k)/2 and J_d = (1−cos(dk))/(2t), extended by continuity. The recurrence J₀ = 0, J₁ = 1, J_{d+1} = 2 + 2(1−2t)J_d − J_{d−1} gives polynomials through degree eight. On each of 16 equal subintervals of [0,1] the test verifies positive definite Bernstein coefficients of

    −20 Σ J_d (L_d−3U_d) − 9 A

in per-attempt forms, even after subtracting .1 times the identity. Their convex combinations prove mean Q > 1 + .1(1−cos k) whenever cos k ≠ 1. At zero the point reference and the profile agree.

The certificates refer to the rounded banks. As in [two ages](two_ages.md#precision-and-replay), an absolute error ε per recorded mean costs at most 7ε in each three-column form. For example, the distance CDF contrast against .002 costs at most 7ε[8(1/15+1/6)+.002]. At ε = 10⁻⁷ this is below the certified margin of .000002. Since 0 ≤ J_d ≤ d², the continuous inequality costs at most 7(20 × 4 × 285 + 9)ε, below .1 even at ε = 6 × 10⁻⁷. These margins apply to those two inequalities only. No achieved sampling precision or propagation enclosure is assumed.

This is an internal equal-event charge correlation. It separates relative positions from collective displacement on a finite aperture. It does not measure elastic scattering, a running coupling, persistent binding, or the identity of a proton. The two ages and the detector's [fragment and wrong-age limitations](two_ages.md#failures-and-controls) still apply.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.relative_profile" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_relative_profile"
~~~

Omit `--mounted` for the deposited wiring.
