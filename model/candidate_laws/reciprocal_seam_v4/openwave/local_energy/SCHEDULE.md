# Could the energy balance only after the last visit?

**Waiting for a complete cycle does not fix the additive price of the proposed joint action.** On two prepared inputs the address and exchange comparisons coincide through all four visits. The gains in the original field energy differ by **.0000307123** in phase units. Even an arbitrary fixed price on the three words would make identical contributions on the two inputs.

[Signed preparation](schedule.py) · [Receipt](schedule.json) · [Independent checks](test_schedule.py) · [Proposed action](../joint_field/ACTION.md) · [One remote comparison](REMOTE.md)

This is an experiment on the proposed simultaneous electric and exchange step followed by the inherited magnetic step. It is separate from the registered v4 tree release. Use Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the wiring. Field preparation, coherent comparisons, matched counts from a common release and fresh copies are supplied. No clock outside those records is required.

## A four-visit experiment

Use the [three addresses](../joint_field/ACTION.md#reduction-using-the-three-addresses). Put the lower at 10 with two vacancies, and the same compensators at 36, 39 and 74. Use the displaced minimum-fluctuation input of the [first sharp launch](../joint_field/FIRST.md). A visits 10–11 and B visits 10–13. Use ABAB.

1. Supply either of two opposite field displacements below, starting on fresh copies. Perform the held comparison first. At counts 0 through 4 the differences on A and B vanish. At count 5 they separate. This last control distinguishes both inputs from a missing pulse.
2. Allow the visits. At each terminal count compare address probabilities, electric readings on A and B and the signs of exchanges carrying the required electric writes. The two launches give identical answers. Indeed they give the same result for every measurement on the translated words alone.
3. Separately compare the change in the [free quadratic](../joint_field/ENERGY.md#what-to-measure) χQ for each launch between release and the selected stop. The holders can reconstruct it by measuring signed electric combinations on fresh copies stopped for free readout at three delays, including the static part. Subtract the two changes. With the indicated orientation the difference exceeds .000030 at **each** of counts 1 through 4. Absolute aggregate error below .000015 on the difference leaves it positive with the calibration fixed. These are predicted readings. No archived instrument resolution is claimed.

### The two inputs

Use the notation [E, l, K, M and Q](REMOTE.md#what-is-allowed). Define a free electric displacement pₜ obeying pₜ₊₁ = (2I−K)pₜ − pₜ₋₁. Write z = K e for the column of seam 5–21. Choose

    p₂ = 0,       p₃ = −z,       p₁ = z,        p₀ = (2I−K)z,
    p₋₁ = (2I−K)p₀ − z,         q₀ = p₀ − p₋₁.

At release add or subtract (p₀,q₀) to (E,l). Both are transverse, so neither changes a divergence. The index −1 denotes a formula for one input quadrature. No earlier record is needed. These displacements require signed combinations of the calibrated electric and magnetic inputs.

On A and B the first two powers K e and K² e vanish. Hence p₀,…,p₄ vanish there, whereas p₋₁ has entries **322/105705** and **−1/35235**. At count 5 the displacement on the positive launch relative to the unshifted field is the negative of this pair. The difference between launches is twice that displacement. During the electric interval the translated coordinate y is constant. An incident displacement with pₜ zero on the two arms changes the electric generator only through a field term common to all three words, commuting with the word operation. Moving that displacement through the comparison thus gives the freely propagated displacement and no word phase. The magnetic interval is the same linear shear for every word. Induction gives equality of all word comparisons including coherences.

### Where the measured difference comes from

Let b be the unit column of the active seam, P the projector for its tip, ΔP the change of P and D the integral of P(u)−P(0) over the unit electric exponential. The integration parameter defines the action. It is not a reading between clock ticks. Pull all quantities back to the beginning of the visit. The exchange writes J = 3. The actual output X of that visit differs from M(E,l) by

    ΔX = J (b ΔP − K b D, −K b D).

Indeed E changes only on b. The electric generator changes l at rate −K E during the interval and the magnetic operation adds the resulting l to E. This recovers the [exposure comparison](../joint_field/FIRST.md). D need not be read by observing the route.

For any field displacement (pₜ,qₜ), qₜ = pₜ−pₜ₋₁, the free output displacement is (pₜ₊₁,qₜ₊₁). The gradient of Q there is (2pₜ₊₁−qₜ₊₁, 2 K⁺ qₜ₊₁−pₜ₊₁). Pair it with ΔX. At the active seam pₜ vanishes, so the gain on the positive launch minus the gain on the negative launch is

    2 χ J [ pₜ₊₁,b ⟨ΔP⟩ − (pₜ₊₁,b − pₜ₋₁,b) ⟨D⟩ ].

The incident and freely propagated quadratic terms cancel exactly. No factorization of field and matter at the later visits is assumed. Only the first exposure survives in the difference of cumulative gains,

    2 χ J (322/105705) ⟨D₀⟩.

Gaussian integration gives ⟨D₀⟩ = .18147821. With χ = 1/108 the result above follows. Any word price V, including all off-diagonal entries, makes the same contribution on both launches. Thus χQ+V cannot be conserved even just at count four on all inputs. The proof also allows a different word-only price at the beginning and end, provided both launches use the same convention.

## How long can this test run?

For transverse initial displacements the two consecutive free electric vectors are 52 real parameters. The [calculation](schedule.py) checks the map from (p₋₁,p₀) to the two contact values at indices −1 through 24. Use as basis in each vector the columns Kⁱ(e_A,e_B), i = 1,…,13 in that order. The determinant modulo 1,000,003 is **298995**. Denominators are units there. An independent recursion on the rows gives the same determinant.

Hence one can prescribe a nonzero p₋₁ on the first active seam and zero on the other, with both arms silent at counts 0 through 24. The same argument excludes balance for **any ordered sequence of 1 to 24 visits** at the matching stops. Demanding zeros on both arms for 26 consecutive indices forces the whole free displacement to vanish, by time translation of the same matrix. This is a limit of this exact cancellation method. The longer constructions may require large displacements and severe precision. The four-visit example above needs neither inversion of that matrix nor a limiting argument.

## A bound from the first comparison

For either first seam, let x be its initial translated electric reading, w² = g² + (x+3/2)²/36² and g = π/4. For the centre launch the tip probability inside the electric calculation is p(u) = (g sin(wu)/w)². Then ⟨ΔP⟩ is the average of p(1) and ⟨D⟩ is the average of its integral. The initial mean of x is zero. Its variance is below 13. Indeed on the [calibrated transverse spectrum](../influence/ELECTRIC.md#from-a-finite-response-to-the-fluctuations) the variance is the seam diagonal of 27√(K/(I−K/4)). By Cauchy it is at most 18√3 √Kᵦᵦ with Kᵦᵦ ≤ 68/435.

Write sin(wu)/w as the integral of cos(wv) from 0 to u. Differentiating in w² and using |sin(wv)| ≤ wv bounds the derivative of p(u) by g²u⁴/3. At w = g the integral is 1/2−1/π and p(1) minus twice that integral is 2/π−1/2. Put h₀ = g²(13+9/4)/(15·36²). For either first visit,

    ⟨D⟩ > 1/2−1/π−h₀ > .181,
    ⟨ΔP−2D⟩ > 2/π−1/2−7h₀ > .132.

The [receipt](schedule.json) uses rational bounds on π and reports both Gaussian integrations. An equal mixture of the two active addresses cancels these linear contrasts because the conditional two-word matrix remains proportional to the identity. Use a sharp centre for this test.

## Any fixed finite sequence on the unrestricted domain

There is a second exclusion that does not require the two contacts to stay silent. It uses arbitrarily strong incident magnetic preparations. It makes no claim about a fixed power budget, a uniform horizon or how large a practical detector would need to be.

Choose a real transverse eigenvector z of K, oriented positively at the first active seam a. Keep the same sharp electric launch and translate l by T z. Fix a sequence of s ≥ 1 visits independent of the incident field. Write Zₙ = Mⁿ(0,z). At any later input n ≥ 1 the electric displacement on either seam b is T zᵦ sin(nθ)/sin θ, where the eigenvalue is λ = 2−2cos θ. The coefficient never vanishes. Both components are nonzero by [cyclicity](REMOTE.md#why-a-distant-receiver-sees-the-whole-transverse-space). If θ/π were rational, λ would be an algebraic integer since exp(iθ) would be a root of unity. All its conjugates lie strictly between zero and one, so its norm would be a nonzero integer of absolute value less than one.

Subtract T Zₙ from the actual Xₙ. Its residual second moments are bounded uniformly in T at each fixed n. This follows by iterating the free matrix with the displayed ΔX, since both projector differences and their time averages have norm at most one. At n ≥ 1 the translated detuning coordinate on the visited seam is T times a nonzero constant plus a term with bounded second moment. The norm of the projector difference at any internal parameter in each two-word fibre is at most g/w. The probability that the residual exceeds half the imposed shift tends to zero by the second moment bound. On its complement g/w tends uniformly to zero. Thus both ⟨ΔP⟩ and ⟨D⟩ tend to zero for every later visit.

In the mean change of Q at each step, terms quadratic in the bounded residuals stay bounded. Divide by T and let it increase. The remaining coefficient is the gradient of Q at Zₙ₊₁ paired with the mean impulse. Every later coefficient tends to zero. At the first visit Z₁ = (z,z). The electric preparation and first transfer are independent of T, so

    lim_{T→∞} ⟨χQ_s − χQ₀⟩ / T = χ J zₐ ⟨ΔP₀−2D₀⟩ > 0.

Any fixed finite word energy contributes a bounded difference. Therefore **no finite waiting period restores this additive conservation law on all preparations of this joint action**. Field-dependent interaction terms, constraints on the incident preparations or recorded work of another apparatus require independent tests. This result does not apply to the registered tree release or derive an absolute mass.

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.schedule" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_schedule"
~~~

The tests propagate arbitrary impulses through the full quadratic, reverse the free calibration, integrate the active two-word probability and check a magnetic control. The all-horizon argument is analytic.
