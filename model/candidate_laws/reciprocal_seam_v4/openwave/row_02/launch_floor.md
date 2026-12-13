# How much excitation must the whole three-holder launch contain?

**On the first catalogue preparation, every time-independent generator of the same repeated sweep puts the launch at least 1.59110 radians per sweep above its lowest mode.** The smallest attainable mean difference lies in [1.59110, 1.59117]. This includes all choices of whole turns and all common energy offsets. The second electrical setting gives at least 1.61114. The calculation is conditional on the calibrated lines, the preparations and the two-count continuation.

[Measurements](launch_floor.json) · [Decoder](launch_floor.py) · [Independent checks](test_launch_floor.py) · [Line calibration](../rest_reference/README.md) · [Finite beat limits](beat_floor.md)

## The physical distinction

A lower, an upper and a vacancy can be rearranged. The energy needed to excite their collective motion above the least expensive mode in that sector can be positive even if the rest price of a single lower is unspecified. Each comparison below keeps the same three labels. Adding any price per label to the generator shifts the launch and its minimum together. Both readings agree on the difference.

The generator here means a Hermitian K with exp(−iK) equal to the full sweep up to one phase. Even if this describes the records at every sweep, actual instantaneous work on the two contacts can differ. The minimum of K within the preparation is a reference for the comparison. Identifying that minimum with a physical vacuum, or equating this mean with the rest mass of a freely propagating body, would require additional evidence.

## The reports

Use the [Level 202 selection](../slice202/long_13952.md) from release `20261203-electric-seams-v1`, seed 2026120202, radius 13,952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In footprint 79044327023612 the three holders A, H, B are 1442341204, 1442341236, 1442341207. Observer 0 received their initial loads 0, 2, 0 at its own counts 6785, 6784, 6786. The local opening leaves a negative lower at A, a neutral upper at H and B vacant. The enrolment and changes are recorded. The absolute field, parked exterior, repeating free schedule and detectors are supplied on fresh copies. There is no inference of natural post-settlement motion.

Leave both contacts active, ordered by their recorded priorities. On separate copies at 2, 4 and 6 continuing counts, ask whether the lower has returned to its launch holder. If so, ask for the even or odd sign of exchanging the upper and vacancy with their writes. Give all other outcomes the third bin. Use one whole exchange for neighbours or the three whole exchanges HA, AB, HA for opposite leaves. These restore the intervening label. The final electric readings agree because the tree fixes the writes. The calibrated sign analyser must preserve coherence between the two accepted placements. No intermediate location is read. At count 18 a separate copy simply checks all three original labels.

Interchanging the names of the upper and vacancy everywhere commutes with the dynamics because they have equal charge and the exchanges just permute the names. The two signs therefore evolve independently. A sharp launch has weight 1/2 in each sign. When the lower returns, each sign subspace has only one possible direction. This is why the sign test gives the return amplitude squared in each subspace including its launch weight.

## A lower bound from one ordinary location question

On a single stop at count two just check whether the lower is back at its initial holder. The two sign bins already add to this probability P. No sign analyser is needed to ask that simpler question. The [previous terminal record](../slice202/long_13952.json) independently gives the same P to within the sampling allowance. In the first setting A reads P ≈ .250302.

For any unitary sweep with a generator bounded below, subtract its lowest energy. Call the resulting generator L and measure it in radians per sweep. The overlap between the release and its return has magnitude at most √P since the release lies in the yes subspace. For x ≥ 0, 1−cos x ≤ 3x/4. Indeed, above 8/3 the right hand side is at least two. The only possible interior maximum of 1−cos x−3x/4 on [0,8/3] is at x = π−asin(3/4) > 9/4, where 1−cos x = 1+√7/4 < 27/16. Hence

    1 − 3⟨L⟩/4 ≤ Re⟨exp(−iL)⟩ ≤ √P,
    ⟨L⟩ ≥ 4(1−√P)/3.

The result also holds with an untouched purifying reference. With the adverse probability endpoint the first launch gives **at least .66626 radians per sweep**. Every setting exceeds .3902. This version requires no spectral calibration, parity symmetry or particular number of lines. It requires a repeatable unitary description with the same release and return question. The bound can be zero on a stationary launch.

## From six frequencies to six mode weights

Use the [three calibrated angles per sign](../rest_reference/beat.json), with the [interval check](../rest_reference/beat_test.py). These lines come from the specified dynamics and calibration. The decoder uses no eigenvectors. Let wᵢ be the normalized launch weights within one sign, and pₙ the unconditional probability of the corresponding sign and a returned lower after n sweeps. Then

    2 pₙ = |Σᵢ wᵢ exp(−inθᵢ)|²
    1 − 2 pₙ = Σᵢ<ⱼ 2[1 − cos(n(θⱼ−θᵢ))] wᵢ wⱼ.

The three stops give a three by three linear system for the pair products qᵢⱼ. All intervals in these twelve settings are positive. Infer wᵢ = √(qᵢⱼ qᵢₖ / qⱼₖ) and divide by two to obtain the unconditional weights Wᵢ. For the first preparation the even weights are approximately .161107, .049102, .289791 and the odd ones .289791, .049102, .161107. The launch is a mixture of frequencies in this measurement.

**Control across the two signs.** A price of .02 radians per sweep on every odd line leaves these six frequencies unchanged. The return to the original sharp word at nine sweeps has probability |Σᵢ Wᵢ exp(−9iθᵢ)|². For the first setting the calibrated lines predict .355837 to .355881. The rival predicts .335317 to .335360. The fresh simulated rate is .355860. All twelve original predictions pass and all twelve shifted controls fail. One held reading separates these two hypotheses. It does not by itself establish the whole calibration.

## A bound independent of the choice of whole turns

With six distinct multipliers, a generator commutes with its exponential, so each line is its eigenline. Suppose line k is the lowest. Any other line j has a nonnegative energy difference congruent to θⱼ−θₖ modulo 2π. Its smallest possible value dⱼₖ is that directed difference reduced to [0,2π). Every other choice adds a nonnegative whole number of turns.

    mean elevation ≥ minₖ Σⱼ Wⱼ dⱼₖ.

Equality is attainable among unrestricted Hermitian logarithms by putting the minimizing line at zero and using its six directed distances. The result is sharp in that class. A locality or work requirement could restrict the permitted generators further. There is no finite upper bound over all lifts. This comparison applies to a single preparation and a single repeating schedule. It does not compare generators belonging to different exterior fields.

The sign banks alone are insensitive to conjugation and to a separate constant in either block. Even the sharp check cannot distinguish simultaneous conjugation. The signed orientations and relative phase origin come from the calibrated transfer rule. If only the three spacings within each sign are trusted, minimize separately over both orientations and all three choices of lowest line for each sign. Sum using the unconditional weights. This more permissive bound still exceeds .8678 radians per sweep on all twelve settings.

With the signed calibration, all twelve settings give a floor above 1.43711 radians per two counts. With [one Planck time per committed record](slow_release.md#what-the-clock-converts) and the usual phase-to-energy relation, the first lower limit is about 9.71 × 10²⁷ eV. This is a conditional bound on the energy in the prepared excitation relative to its own sector minimum. The three-holder preparation includes localization and field energy. The bound gives no lower limit on an electron mass.

## Precision

Each simulated bank has 2⁴⁶ trials. Across 12 settings the 72 sign bins used and 12 sharp controls fit the simultaneous 99% binary allowance ε in the receipt. Multinomial input probabilities are rounded to 12 decimals. Each line has numerical radius η = 10⁻¹⁰ radians for the supplied coefficients. Additional systematic errors in source preparation, clock, calibration or isolation are outside this allowance.

For the nominal coefficient matrix M and computed inverse V, the error on pair product i is bounded by the sum over n of |Vᵢₙ|(2ε + 4nη/3), plus maxⱼ |(VM−I)ᵢⱼ|/3 and arithmetic padding. This uses Σ qᵢⱼ ≤ 1/3. The implementation adds 10⁻¹¹ to coefficient and product error budgets. Bound every ratio with adverse endpoints, check that the weights can sum to one, and reject overlapping phase arcs before taking directed differences. The nine-sweep amplitude error uses the sum of the weight half-widths plus 9η. Numerical checks compare all inferred weight intervals with a direct six-word unitary calculation. This is a floating-point error budget with calibrated phase intervals.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
python -B -W error -m "$p.launch_floor" --mounted
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_launch_floor"
~~~
