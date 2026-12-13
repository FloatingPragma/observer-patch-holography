# Can an extra field comparison balance the work at both visits?

**Yes in a controlled example.** One additional pair of linear field readings lets a charge at 10 trade its measured address energy for one quantum of a field that the same holders can read. Either tip can return that quantum to the centre. The energy stays fixed through an arbitrary choice of visits. The cycle requires no balance register. It alters propagation and gives the centre a special role. Neither change is in registered v4.

[Operation](isolate.py) · [Predictions](isolate.json) · [Checks](test_isolate.py) · [Two-contact restriction](PATCH.md) · [Individual seam survey](width.md)

## The discriminating records

Use Level 1 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Start with the same lower at one of three addresses and two vacancies in the [four-contact experiment](../joint_field/README.md#why-the-random-start-is-useful). A visits 10–11, B visits 10–13. Compare ABAB at continuing counts from a common release, one visit per matched count. All terminal tests use fresh copies. The wiring is deposited. The control operations, aligned durations, access to the wider comparisons, calibrated preparations and readouts are supplied.

* **Return.** With the original displaced field and the three equally likely starting addresses, the centre returns less than 25.9% of the time at count four in either construction below. The earlier joint calculation gives 32.43%. Every conservative alternative in the [smaller class](PATCH.md) gives exactly one third. The difference precludes replacing the earlier action by this one while keeping all its predictions.
* **Transfer of work.** In a separate single-quantum experiment compare the centre probability and the electric square in the selected mode. An identity through every switch predicts their sum in common units. A four-stop test separates continued exchange from any one-time preparation of the isolated mode followed by its free propagation.
* **Cost in range.** Send the original charge-return pulse A, once. On 6–20 the inherited response at count two is −2/45, whereas the first construction gives zero when activated after the return. The local field change can therefore be checked independently of the probability of a charge transfer.

These are observer predictions for an experimental interaction. A reduction in the number of accessible combinations need not be a reduction in spatial reach.

## Select a field direction

Use the [calibrated step](PATCH.md#a-local-canonical-pair-and-a-neighbour). Strip off the actual address write 3 e_A P₁₁ + 3 e_B P₁₃ from the electric reports, then subtract the known central component of y. Work on the transverse space where K has eigenvalues strictly between 1/8 and 1. Define current and previous free quadratures

    X = K⁻¹ᐟ² y,      T = K⁻¹ᐟ² (y−l),      [Xᵢ,Tⱼ] = −i d δᵢⱼ,     d = 1/(2χ).

The inverse here is a derivation tool. The actual local readings use signed linear combinations of y and y−l. Choose a real selector b and set

    n = bᵀ K b,       u = K¹ᐟ² b / √n,       x = uᵀX,      t = uᵀT,
    r = uᵀ K u,       w = K u − r u,         P = u wᵀ + w uᵀ.

Use u and w only. They are orthogonal. For example x = bᵀy/√n and wᵀX = (K b − r b)ᵀ y /√n. The same weights work for the other quadrature. There are two ways to obtain the comparison.

1. **One more linear pair.** Choose b = e_A. In addition to A and B allow the linear pair selected by K e_A. This combination involves 20 links. The two electric readings of the original returned A pulse alone give r = 2 − δE₂/δE₁ = 1978/3045. The supplied signed chart determines the combination. Symmetry of K lets the holders calibrate the weights by sending a pulse from A. The [two-contact theorem](PATCH.md) excludes an imbalance of the uniform return with no additional pair in this class.
2. **Three more individual pairs.** Use the [five selected seams](width.md) in order A, B, 14–17, 34–35, 74–75. Choose b with coefficients (0,1,−1,0,0) in this list. Modulo the kernel of K, the vector K b has coefficients (2,10,−10,4,−2)/15 in the same list. Here r = 2/3. No choice of only one or two extra individual pairs on this chart escapes the obstruction. The single alternative triple with the same transverse span works by changing the selector coordinates.

The minimum concerns the number of added field pairs for a nonuniform response on the uniform word launch under the hypotheses of the patch theorem. In counting individual seams, a redundant direction including a bridge adds only fixed information on this sector. Neither minimum concerns the necessary time to collect those reports or the simplest complete law.

## A source action and a conserved price

Replace K in the transverse recurrence by K′ = K−P. This operator is the direct sum of r on u and the compression of K to its orthogonal complement. In particular the spectral bounds survive. Among real symmetric matrices leaving u invariant as a line, this is the unique nearest to K in Frobenius norm. In a basis beginning with u the two off-diagonal blocks must vanish, and any change of the two retained blocks increases the squared error. This is a choice of class and distance.

Use F′ = F exp(iχ Xᵀ P X). Conjugating T by the phase before F sends T to T−P X. Consequently

    F′† (X,T) F′ = ((2I−K′)X−T, X),
    H′ = χ [ XᵀX + TᵀT − sym(X,(2I−K′)T) ].

Substitution proves conservation of H′. The change of price from the original quadratic on y is just −χ sym(X,P T). The static terms are unchanged within this translated sector. Switching to the physical E convention adds the explicit local interaction needed to remove the address write from the free price. The new price cannot be equated to the physical field price alone.

The corresponding discrete field action in these coordinates has interval contribution

    L(X,Y) = [‖Y−X‖² − Xᵀ K′ X] / (2d).

Vary the internal X values holding endpoints fixed to obtain the recurrence. The outgoing canonical momentum at Y is (Y−X)/d. Thus the quadratures at the next record have the same bracket. Relative to the inherited action the change is +χ Xᵀ P X. The choice of metaplectic phase common to all words is immaterial here.

Write c = 1−r/2, s = √(1−c²) and a = [s x + i(c x−t)] / √(2ds). Then [a,a†] = 1, F′† a F′ = (c−i s)a, and the u part of H′ is s(a†a+1/2). For each selected tip j use the same exchange

    Vⱼ = g ( |j⟩⟨10| a† + |10⟩⟨j| a ),      g = π/4,
    Uⱼ = F′ exp(−i Vⱼ),                        H = H′ + s |10⟩⟨10|.

The electric translation for each hop is implicit in the common coordinates. Every extra displacement is transverse, so the same Gauss difference holds. This pulse can be defined by the [first-order amplitude action](../joint_field/ACTION.md) with generator Vⱼ on a unit visit before the free step. The parameter inside that exponential is not a second physical clock.

Both pulse terms preserve a†a + P₁₀ and commute with the complementary modes. This proves the common balance on every number sector with no assumption of a cutoff, including at a change of partner. Conversely, if the field quantum costs s, conserving its sum with an address-only diagonal energy for arbitrary launches forces the two tip prices equal and the centre higher by exactly s. No numerical mass target enters. **The conversion of centre occupancy into one quantum is imposed.** The chosen operation selects a preferred address and isolates a mode. It supplies no rest calibration for a translating body. Switching this entire apparatus on or off would need a separate measurement of work.

## How the holders can tell that work continued

First supply |10,0⟩, meaning the centre with the isolated mode at its minimum. After each visit only |10,0⟩, |11,1⟩ and |13,1⟩ are possible in that sector. Measure the position and the corresponding electric coordinate on separate stopped copies, subtracting the address write for the field measurement. With V = d/(2s), a terminal comparison yields

    ⟨x²⟩/V = 1 + 2 ⟨a†a⟩,      Pr(10) + ⟨a†a⟩ = 1.

The first equality uses orthogonality of the words to remove interference between different occupations. The second uses the shared conserved price. The [receipt](isolate.json) gives the readings in phase units for both choices of u. With the first choice, the successive centre probabilities are .500000, .250000, .406182, .593682. Work returns to the centre on the last two visits.

Two further controls need no simultaneous measurement of x and t.

* After ABAB, the probability of finding the lower at 13 is 1/16 for either choice. Recording its location after each visit gives 5/16. In the two-amplitude rotation the factor between visits is z = c−i s. At the last visit the terms proportional to z³ cancel and the net amplitude at 13 is −i z/4.
* Launch the lower at 11 with one quantum. Write vₖ = ⟨x²⟩ₖ/V and Δₖ = vₖ₊₁−vₖ. For **any** preparation at stop one followed by the free isolated rotation, including correlated inputs of finite second moment, Δ₃−2qΔ₂+Δ₁ = 0 with q = 2c²−1. Indeed the second moment has a constant and two opposite doubled frequencies. With the four active visits the readings are 2, 5/2, 9/4−q/√2 and 23/8. Their contrast is 9/8+(1/2+1/√2)q+√2 q² > .867 by completing the square. Errors .05 per normalized reading cost at most .4 per contrast with exact rotation calibration. This test excludes free rotation of this **one isolated combination** after a preparation. Multiple unknown modes or an externally driven source require other controls.

## Keep the earlier launch fixed

The earlier [uniform input](../joint_field/balance.json) uses the minimum of the **original** field displaced by a specified electric mean. It need not be the minimum of K′. Here is a bound without replacing it. On the old axes put cᵢ = 1−λᵢ/2, sᵢ = √(1−cᵢ²) and μᵢ = |uᵢ|². Old mode variances are d/(2sᵢ) and the consecutive symmetrized correlations are cᵢ times those variances. Their contribution to the mean occupation above the new mode minimum is

    Σ μᵢ [(1−c cᵢ)/(2s sᵢ) − 1/2]
    = Σ μᵢ (cᵢ−c)² / [2s sᵢ (1−c cᵢ + s sᵢ)].

The numerator sum is ‖w‖²/4. Bound each denominator below with s > .73, sᵢ > .34, cᵢ < 15/16 from the [rational spectral bounds](../influence/ELECTRIC.md#from-a-finite-response-to-the-fluctuations). The initial magnetic mean is zero. Add r χ (bᵀ Π y)²/(s n) where Π projects onto the transverse span. The [exact calculation](isolate.py) uses the original −3,−1,−1 displacement, rational projection and the same χ. This gives a mean occupation below .07094 for the first construction and .04309 for the second.

The uniform address measurement cannot see off-diagonal initial number blocks since the total excitation is conserved. The probability above zero quanta is bounded by the mean. With zero quanta the two initial tips are dark. The centre probability after four visits is [9/16−q/(2√2)]/3 < .201 for either setting, from the same three-amplitude rotation. Grant probability one on every other sector. The resulting upper limits are **.25768 and .23543**. This comparison uses the prior input and prior detector without tuning.

## What propagation changes

For the linear-direction experiment, after an A excursion and return the transverse differences are δy = −3 K e_A and δ(y−l) = 0. This displacement lies entirely in u. With the unmodified free step the next electric difference at 6–20 is −2/45. With the new rule the displacement cannot reach this receiver. Its projection on u vanishes, no address writes touch that link and the orthogonal field evolves independently. The same reasoning gives the [second check](isolate.json) for an injected difference along the five-seam direction. Its drive is a signed linear combination of two responses, requiring a prepared displacement for the nonlinear trial.

These controls answer a narrow question of existence with a measurable cost. The larger comparison is not selected by repair. The [five-label delivery test](PORT.md) retains the twelve booked responses with a supplied reference. Collecting the required readings in a single local count, maintaining the calibrated propagation, allowing energy to radiate and deriving a matter gap without prescribing the conversion remain open. Retain the existing candidate and the [original gauge test](../../GAUGE.md).

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.isolate" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_isolate"
~~~

The tests construct the 26-dimensional field step independently from the chart, compare prices and the bracket, evaluate the displaced input and propagate six number levels directly. The conservation and active three-amplitude identities above do not rely on the finite test cutoff.
