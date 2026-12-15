# Which part of the charge recoil comes from neutral exchange?

**The lowest prepared line gives different returns with the same charged
contact.** Cancelling neutral exchange during the probe gives an inertia
of 2.00013 to 2.00014 controlled cycles per squared cell at f = −1.
Two returns predict an interval containing the third reading. Leaving neutral
exchange active misses that prediction by over .036 on every field.
The controlled motion also fails an exact relativistic rest-energy test.

[Pulse sequences](refocus.py) · [Reader](sharp_scale.py) ·
[Sign probabilities](sharp_scale.json) · [Independent replay](test_sharp_scale.py) ·
[Scalar identities](Reading.lean) · [Commands](README.md#replay)

## 2a · Compare two releases on one input

Use the [four across pairs](displacement.md) on the Level 202 replica,
radius 7,904, seed 2026120202, release `20261203-electric-seams-v1`,
manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep the source correction, electric settings, exterior and two long
delay banks with donor 1557804867 held. The eight receiving sites in order
starting at index 0 are

    1557804864 1557804352 1557804355 1557804354
    1557806465 1557806476 1557806470 1557806471

The archive supplies the opening and wiring. The following interventions
are simulated on fresh copies. Compare the same selected line between
the two banks. A cycle visits the matching within cells followed by the
one between cells. Give each matching four continuing counts at every
holder. In the ordinary setting use one visit and three waits with the
extra electric phases compensated. In the second setting use four visits
and charge phases to cancel neutral exchange. The eight counts include
waits. The [bare comparison](level_202.md) takes two counts per sweep.
Their inverse curvatures agree per cycle of motion. Their clocks differ.

### Charge phases and neutral turns

Use the symmetric charged contact U with rows (a,h), (h,b), including
the relative electric price. Its calibration comes from the registered
[generator](../../../SPEC.md#the-local-comparison). A phase acts only
on the site reporting the lower. All waiting sites pay their electric
prices. Correct extra waits and extra idle prices by the corresponding
charge phases. Subtract the common packed electric price on both arms.

Leave the first charged visit unchanged. For the other three put

    y = (b/a) exp(2i arccos(1/(2|a|))),     J = U diag(y,1) U,
    z = −b J₂₁/(h J₁₁).

Here |a| = |b| > 1/2 and h is nonzero. Since |ay+b| = 1, the transfer
magnitude of J equals |h|. Thus |J₁₁| = |a| and |z| = 1. The lower
left entry of U diag(z,1) J vanishes, so this unitary is diagonal.
Remove its two phases. All four visits together act by U on a charged
pair. On a neutral pair the odd part takes phase −i on each visit,
hence all four visits give identity. In the ordered list of neutral
labels skipping the lower, a charged hop preserves the list. This
proves factorization of the controlled motion for any initial correlation
between the charge and the neutral labels on this path.

For the readout return use the matchings in reverse order, with fresh
forward visits. Let R = diag(−b/a,1) and L = U R U, which is diagonal.
Then L† U R = U†. To invert the four-visit sequence use this inverse
on its first visit and the same three-visit cancellation. To invert
the ordinary setting precede the inverse charged visit with L† U R U.
The three neutral turns give the inverse neutral turn. Include a
compensated wait. Both settings take eight further counts per cycle
undone. These are supplied detector operations.

### Read the arrivals

For each initial site i and stop t = 1, 2, measure the sign score
with the insertion

    Pᵢ (F†)^t Pⱼ F^t Pᵢ

for each destination j, where F is one cycle and P tests the lower.
Use the [two-sign protocol](displacement.md) with a fair choice at each
projection between identity and a sign flip on the selected site,
reversing the score on the flip choice. This inserts (I−(I−2P))/2.
The packed arm makes the round trip unchanged. Divide the real score
by the zero-stop real score for Pᵢ. This gives the conditional arrival
probability on the isolated line, including every initial position.
On separate copies the insertion (F†)^t Pᵣ F^t (2X/3−1) reads the
[pulse slope](recoil_work.md) from its imaginary part multiplied by −3
after blank normalization. Here X is cell number and Pᵣ selects sites
4 through 7.

At f = −1 the two-cycle slope across the middle is .32860 with neutral
exchange and .22258 after cancellation. For the ordinary release, the
two-cycle probabilities of reaching 1557806465 summed over the eight
sharp starts give 1.02050. On each field one of the central two sites
has a sum above 1.020. A fixed unitary on the eight charge positions
alone gives exactly one by row normalization, even in an arbitrary
trapping potential. The same holds for a fixed mixture of such
unitaries. This excludes that description of the conditional records.
It allows other active labels and preparations correlated with the start.

## 1 · Infer the curvature and predict a third return

Observer 1557804354 uses the returns to site 3. Through three cycles a
return cannot cross a missing end link and come back. Each matching
moves at most one site even with repeated visits. Reaching the nearer
exterior and returning needs at least eight such movements.

For the refocused motion extend the alternating interior as in the
[push test](source_push.md). Strip the common phase. Write p for
the charged hop probability, z = 1−p, and u for the complex amplitude
of staying at site 3 over a cycle. Then |u| = z. With A = Re u the
two-site cycle has determinant one and half trace A−p cos k at cell
pitch k. The diagonal entry at the measured parity is u−p exp(±ik).
Average the diagonal entries of the first three powers of the cycle
matrix over k to select returns. Cayley–Hamilton gives the amplitudes

    u,    u²−2pz,    (4A²+2p²−1)u + (4p²−2)A.

For return probabilities r₁ and r₂, z = √r₁ and
8pz A² = (z²+2pz)²−r₂. To select the sign compare the two quadratures
of the stay with the transfer to site 1. For the latter, project onto
site 1 and return the lower through site 2 to site 3 by two
[charged odd tests](recoil_work.md). Score zero on an odd result.
Project onto site 2 after the first test and site 3 after the second.
Each coherent complement contributes half the
swap. The same neutral order returns. The ratio of stay to routed
transfer is −4u/p, with real part below −3.98. Hence A is positive.
The third return is a separate check on the model.

| Field | Controlled inertia | Predicted third return | Measured third return |
|---|---:|---:|---:|
| −1, −2 | 2.00013 to 2.00014 | .06282 to .06285 | .06283 to .06284 |
| 0, −3 | 2.00120 to 2.00121 | .06549 to .06552 | .06550 to .06551 |

The same two-return fit on the ordinary release predicts .09226 to
.09228 at f = −1. The third reading is .05309 to .05310. Halving only
the neutral exchange gain during the four-visit probe preserves the
alphabet, signed writes, routing and first return. Four neutral visits
then give a swap, inverted on return. The second return rises by over
.14 on each field.

## 2b · Test a common rest energy within each field

Put q = A−p and s = √(1−q²). The lower branch above its minimum has
phase increment Δ(k) = arccos q − arccos(q+p(1−cos k)). Thus the
inverse curvature I is s/p. Test the interpretation that energy
increments and momentum are proportional to cycle phase increments
and cell pitch. Allow a separate speed v and rest phase E₀ for each
field. The quadratic term of 2E₀Δ+Δ² = v²k² requires v² = E₀/I.
The [mass-shell increment](../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L675)
then requires E₀ = IΔ²/(k²−2IΔ).

Evaluate the inferred branch at the [separately calibrated pitch](level_202.md)
near 2/3 and twice that pitch. These are predictions of the repeated
interior, with no assumption that a kicked wave occupies just one line.
For f = −1 the required rest phases lie in [1.49369, 1.49389] and
[1.47737, 1.47745] radians per controlled cycle. The intervals are
disjoint on every field.

Even on an open interval around zero the same exact interpretation
fails. Write Δ = a k² + b k⁴ + c k⁶ + O(k⁸). Expanding the cosine gives

    a = p/(2s),   b = −a/12 + qa²/(2s),   c = a/360 + qab/s + a³/6.

The fourth-order fit E₀ = −a²/(2b) also needs ac−2b² = 0 at sixth
order. The [reader](sharp_scale.py) bounds this residual below
−.000043 on each setting. This allows an approximate low-momentum
description and different definitions of energy or momentum. It
provides no electron identification or laboratory mass.

Allow 10⁻⁹ absolute error per calculated binary probability, including
the [delay leakage](displacement.md). Each real starting score exceeds
.0008. Dividing two scores gives error below .000006 on a conditional
probability and .00005 on an arrival sum. The two orientation scores
have modulus above .0001, so their phase errors are below .000031.
The return and dispersion tests propagate intervals. The independent
tests check all 630 input words for each matching and compare the
Taylor coefficients with a high-precision matrix calculation. The
calibrated pulses are assumed exact. Sampling and apparatus errors
would require separate bounds.
