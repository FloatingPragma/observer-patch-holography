# A field action inferred at two contacts

**Observer 10 can use returned-charge interference on just two links to predict a separate four-contact calculation.** The instrument recovers the field response and fluctuations at those contacts. It predicts an arrival probability of .324262 on a uniform preparation where an externally prescribed reversible drive gives 1/3. The same readings recover three coefficients of the field action and predict an independent transfer at a fourth holder.

[Electric records alone](ELECTRIC.md) give another route to these predictions. Two contact responses supply the kernel on a specified input. The [preparation test](ELECTRIC.md#how-to-test-the-preparation) and [sensitivity bound](ELECTRIC.md#is-the-motion-difference-large-enough) use no arm superposition.

[Meter and assumptions](README.md) · [Recorded inputs](meter.json) · [Geometry calculation](geometry.py) · [Face coefficients](geometry.json) · [Forecast](predict.py) · [Outcomes](predict.json) · [Checks](test_influence.py)

## Which action?

There are three distinct steps to the inference.

1. The [inherited free action](../../research/observer_clock/ACTION.md#2-a-discrete-field-action-and-its-independent-recovery) fixes the field step between booked writes. For a face variable q the contribution per interval is
   `L = (q′−q)ᵀ A (q′−q)/(2h) − h ‖E₀+Cq‖²/2`. Here E₀ is the fixed charge reference in a source-free interval. A is the diagonal of chart areas, C is signed incidence and h = 1/3 in the supplied calendar.
2. The [returned-charge experiment](README.md) obtains a quadratic action on two histories using interference of different sources. This can account for what the observers at those links see when the field is unread.
3. [Joint evolution](../joint_field/ACTION.md) allows the lower to move coherently while the complete field evolves. Using the recovered action there tests a proposed extension. Its crossing between charge sectors and the order of the factors are extra physical assumptions. Registered v4 only releases the material on a selected tree with exterior held fixed.

## From two-port probabilities to a local description

At each of five matched field counts an individual excursion places the lower at 11 or 13 for that one interval, with the original matter then restored. Index these ten commands by i = (interval, link), A before B. Measure the two plus probabilities for each command against idle and each unordered pair of commands on fresh copies with the same final count. The raw inputs are 55 pairs of probabilities. Use the [complex overlaps Z](README.md#the-preparation) to set

    Gᵢᵢ = −2 log |Z(0,i)|,
    Gᵢⱼ = log[Z(i,j) / (conj(Z(0,i)) Z(0,j))],    Gⱼᵢ = conj(Gᵢⱼ).

The phase bound in the meter justifies the principal logarithms. These are inner products of ten coherent displacements. The action uses N = Re G for fluctuations and R = Im G for the signed response. A specific change to the unknown apparatus phase on each entire arm leaves G unchanged. An extra phase .01 on just the pair (6,8) shifts the recovered phase by .01. Such inconsistent references have to be ruled out by the apparatus.

A path with one command per chosen interval has real indicator vector v. Its displacement is the sum of the selected displacements by linearity. The [one-count delay identity](README.md#what-the-phase-measures) gives the signal price vᵀ R (delay v), padding the last interval with idle. The predicted electric change on link j at a later interval boundary is

    δyⱼ = − Σ_{i earlier than j} vᵢ Rᵢⱼ / (χ J),      J = 3.

To see the sign, write the charge translation in the moving frame of the free field. The command contributes exp(−i 2χ J Fᵢ) up to a scalar, where Fᵢ is the centred free electric reading. With the [declared bracket and preparation](../../../reciprocal_seam/SPEC.md#declared-construction), (2χ J)² ⟨Fᵢ Fⱼ⟩ = Gᵢⱼ. The commutator is scalar. Conjugating the later Fⱼ gives the displayed response. The calculation of the later readings uses the coefficient recovered from A. The first A response in that calibration is an input. Of the 81 sharp schedules the phase of `AB.A.` is also tested directly using three complete arms.

## A check on geometry from a different source

Use the four known signed incidence rows of the [Level 1 chart](../../research/observer_clock/WEIGHTS.md). A = 10–11 shares face 0 with B = 10–13 in opposite orientations. Their other faces are 7 and 8 respectively. The third link D = 10–36 borders 7 and 8. Receiver 0 reads 0–3, which sees face 0 and a different fourth face. For one count of separation the A,B block of R is χ J² K with K = h² C A⁻¹ Cᵀ. Thus

    w₀ = −K_AB,    w₇ = K_AA − w₀,    w₈ = K_BB − w₀.

These are the three local weights h²/A_f. They give 2/87, 1/9 and 2/15. In the supplied calendar the inferred areas are 29/6, 1 and 5/6. All agree with the withheld corner counts. Reading only the two self responses leaves a continuous ambiguity. Adding .01 to w₀ and subtracting .01 from each other weight keeps those responses and changes the D price by more than .0029.

For a new transfer the lower trades with a colour at 36. Their signed change is +4. After one interval and return, electric changes on A, B, D and 0–3 respectively must be 4/9, 8/15, −44/45 and 0. The zero is a discriminating control since the other two transfers give opposite signals at observer 0. The new charge gives 16 χ (w₇+w₈) = **44/1215** for the signal price. The Collider step and a separate three-arm phase agree. These are held predictions on the same synthetic chart.

The local readings fix field coefficients. For any positive scale b, taking h to b h, all areas to b² A, κ to b κ and magnetic amplitudes to B/b preserves K, χ and the electric reports. It also preserves the dimensionless modal commutators and phases. This compares possible calibrations outside the fixed source declarations. A supplied chart area cannot by itself establish physical area in a reconstructed three-dimensional volume.

## Eliminating the field without discarding its response

At each active contact the [source generator](../joint_field/ACTION.md#reduction-using-the-three-addresses) has three lower locations and one of two signs for the neutral spectators. A displaced word pays the additional diagonal χ(9+6mᵢ+6Fᵢ), including when that contact is waiting. Here mᵢ is the measured idle mean at the start of the interval. Let u and v be the integrated times on these two displaced words, respectively in the conjugate and forward history, in fractions of one comparison. Set μᵢ = χ(9+6mᵢ). The two command operators within one interval commute. The exact Gaussian field factor multiplying the matter histories is

    exp(−(v−u)ᵀ N (v−u)/2 + i S(u,v)),
    S(u,v) = −μᵀ(v−u) + Σ_{i<j} Rᵢⱼ (uᵢ+vᵢ)(vⱼ−uⱼ).

Indeed chronological multiplication of displacements on one arm supplies the phase Σ_{i<j} Rᵢⱼ vᵢvⱼ. Subtract the other arm's phase and add Im(uᵀ G v) from the final overlap. Expanding each pair gives the [causal identity](Work.lean). Differentiating with respect to the later difference in the two histories at equal paths gives −μⱼ plus twice the summed earlier response. This is precisely the retarded electric correction above multiplied by −2χ J. Setting u = v gives unit overlap. Keeping the real fluctuations alone would lose the signed back reaction.

For the charge amplitude use the [existing two-word path expansion](../joint_field/histories.py) with declared g = π/4. The independent [decoder](predict.py) needs the fringe probabilities, idle electric means and one signed change on A. It uses no mode eigenvectors, chart weights, field price or arrival probabilities as inputs. It evaluates the expansion at five quadrature nodes per occupied interval. The targets are read only afterwards from the [oscillator calculation](../joint_field/flight.json) and [uniform controls](../joint_field/balance.json).

| Probability at observer 10 after four visits | Recovered action | Drop R after calibration |
|---|---:|---:|
| Lower initially at 10, upper at 11 | .301928 | .302232 |
| Strict opening with its relative sign | .195718 | .196383 |
| Same lower alternatives with the neutral upper removed | .309389 | .309537 |
| Uniform lower location and two vacancies | .324262 | .333333 |

Over four stops, four launches and three destinations the largest difference from the deposited results is below 1.4 × 10⁻¹¹. This is numerical agreement between predictions on the same model. The earlier [oscillator truncation bound](../joint_field/ACTION.md#error-from-the-occupation-cutoff) and the meter's phase error apply to different operations. The comparison assumes ideal probabilities and does not propagate a finite shot budget through the entire inverse.

## Can the local comparison detect the energy problem?

Yes, conditional on the same joint update and Gaussian input. Start with the lower equally likely at 10 or 11, the upper at the other end, the same translated field distribution and the first electric mean zero on A. The [first-visit identity](../joint_field/ENERGY.md#why-the-sign-of-the-change-is-forced) gives the gain of χQ as

    L ⟨(g/w)² sinc(w) [sinc(w)−cos w]/4⟩,
    L = R₆₈,    w² = g² + b²,    b = 3χ(x+3/2).

The indices start at zero. L is A's measured delay angle, g is the common exchange angle, x the initial electric reading on A. The measured single-arm visibility gives Var b = G₀₀/4 = −log |Z(0,A₀)|/2, where A₀ means the A trip in interval zero. Thus three comparisons on A to obtain the delay phase, one single-arm visibility and the local electric difference suffice. With g = π/4 the Gaussian prediction **.00048519343** agrees with the [separate three-snapshot field measurement](../joint_field/energy.json). The mean exchange sign and position probabilities on the two-word mixture are unchanged. This discrepancy precedes any change of partner.

A finite tolerance check grants the [independent angle range](../threshold_readout/branches.md#finite-precision) .78527–.78552 on this contact. That transfer of the clock and rate is a hypothesis. Allow .0001 error on each of the two plus probabilities per fringe, .001 on the subtracted electric change, and the meter's respective errors on L and χ. Lowering the visibility by 2√2 × .0001 gives Var b < .004217. The fraction with w > 1 is at most ⟨b²⟩/(1−.78552²) < .01632 because ⟨b⟩ = 4.5χ. Below this cutoff the bracket is at least 25 × .78527²/432 and elsewhere at least −1/16. The lower limit for L times the resulting lower bound exceeds **.0003507**. These bounds are for the stated sensitivity study with the other assumptions exact. No positive residual for registered tree motion alone is implied.

## Which conclusions follow?

A specified Gaussian field and its influence on two contacts have a source-derived effective action. The charge response is retarded and the unread field reduces interference. The three inferred areas test the forward dependence of that action on supplied geometry. The [switching and first-contact work problem](../joint_field/ENERGY.md) still applies to the proposed joint update.

The [finite gravity implication](../consensus/METER.md#which-hypotheses-are-now-covered) also needs an independent fixed-proper-volume comparison, a stress identification and the response of the geometry on that same variation. We cannot identify these by assigning the measured field weights the names of those quantities. No Einstein action or absolute rest price is inferred here.

[Replay and source hashes](README.md#replay)
