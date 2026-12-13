# Can one energy pay for two different transfers?

[Experiment choices](PLAN.md#compare-a-single-action-with-both-contacts-available) · [Exact bounds](common.json) · [Calculation](common.py) · [Independent checks](test_common.py) · [Alternating control](CYCLE.md)

**Yes, on one proposed extension with both contacts continuously available.** The energy an observer can reconstruct is conserved for every duration. A charge released at 10 has probability greater than .08 at **each** of 11 and 13 after one count. Observers at 6–20 and 34–73 must both see an electric difference from holding it still. They see it one count earlier than a comparison restricted to the earlier free step and local electric exchanges would allow. This is a physically different prediction. It gives a way to test the proposal.

No received record on the registered v4 bridges establishes this joint rule. The earlier zero-range condition is a choice about retaining the short reach of one indicated update. Resolving whether that condition follows from local availability of records is an independent requirement. The count is a supplied duration in the experiment and has no conversion to light travel time here.

## Action and measurement

Use the [Level 1 field preparation](../joint_field/ACTION.md) with the lower sharp at 10, two vacancies, displaced c5 input and compensation at 36, 39 and 74. Hold other material contacts. Let A be 10–11 and B be 10–13. Use both rotations with the same coefficient g = π/4 per unit exposure. This retains the per-link rate while changing how much exposure two mutually incident links receive in a count. At fixed contact set choose the principal continuous interpolation of the [measured free map](../joint_field/RANGE.md#keep-the-exact-free-operation). Set

    H = H₀ + g(I−S_A) + g(I−S_B),
    H₀ = χ (‖E_longitudinal‖² + Σ_λ W(λ) Q_λ),
    W = θ/sin θ,   cos θ = 1−λ/2,   W(0) = 1,
    L = (i/2)(ψ† ∂τψ − (∂τψ†) ψ) − ⟨ψ,Hψ⟩.

The same source defines the two swaps with their charge writes. The graph, active domain, sign, action unit and duration are supplied. Each term preserves charge minus divergence. With the zero central face flux, the positive quadratic is the direct sum over three translated free sectors. Adding two bounded exchanges preserves self-adjointness on its domain. Variation with respect to ψ† gives the flow exp(−iτH). Conservation of H then follows for all times. No partner is turned off inside the interval. Ending the preparation and stopping the comparison require their own work accounting if included. No claim concerns a time-dependent set of available neighbours.

Read each exchange sign on its own terminal copy. Its contribution is 2g times the odd frequency. Hold the charges fixed without changing the field after release on further copies and take electric records with zero, one and two further free steps. Use the [three-acquisition identity](../joint_field/ENERGY.md#what-to-measure) for each Q_λ and weight it by W. The longitudinal term comes directly from the same signed electric comparisons. Use the same subtraction on both sides. This gives a measurable energy test even if the exchange signs and the field need different instruments. In the absence of both contacts the free operation at each integer count is exactly the inherited one. A different choice of frequency branch could agree at those counts and give a different interior interpolation. The construction selects a branch and the additive sum over links. It does not derive their unique physical necessity.

## Why both tips respond

Use translated electric coordinates y with the lower at 10 as origin. Write Pᵢ for occupation of tip i, i = A,B, and J = 3. Then E = y + J Σ eᵢ Pᵢ. In this basis the swaps act only on the three addresses. Compare with free evolution at the original charge placement times the independent exchange graph. The difference is diagonal with value zero at 10 and at tip i

    Vᵢ = χ (2J [W(K)(y−l/2)]ᵢ + J² W(K)ᵢᵢ),     l = h C A⁻¹ Φ.

Here K = h² C A⁻¹ Cᵀ. The reference exchange matrix divided by g has rows (2,−1,−1), (−1,1,0), (−1,0,1). Its symmetric modes have eigenvalues 0 and 3. Hence at either tip the reference amplitude has magnitude 2 sin(3gt/2)/3 ≤ gt for 0 ≤ t ≤ 1. Its occupation derivative is j₀(t) = (2g/3) sin(3gt).

**Size of the perturbation.** The [positive pivots](common.json) of 9A−CᵀC give 0 ≤ K ≤ I, with A here the diagonal area matrix. Thus θ ≤ π/3 and W ≤ 5/4. Completing the free quadratic bounds the squared norm of the vector of means of y−l/2 by the initial displacement price 11 without χ. On each transverse axis the c5 variance of Y is 27√λ/√(1−λ/4) ≤ 18√3 < 32. The combination Y−√λ Z/2 has variance (1−λ/4) times that value, by the stationary covariance. The free rotation preserves it. Central fluctuations are zero. The triangle inequality on the coherent free vector now bounds the norm of Vᵢ applied to that vector by

    [(15/2)√(11+32) + 45/4] / 108 < 9/16.

The two tip components are orthogonal. Integrating their joint norm in Duhamel’s formula bounds the difference of the full and reference vectors by (9/16)g t²/√2 < .32 t². These inputs lie in the common quadratic domain. Projecting at t = 1 gives a lower bound for each tip probability of

    [ (2/3)(x − x³/6) − .32 ]² > .08,     x = 3 × .785 / 2.

Use .785 < g < .786 and the positive increasing sine on this interval. The current i[H,Pᵢ] is the same bounded operator as in the reference because V is diagonal. It has norm g. Hence each actual current mean differs from j₀(t) by at most 2g times the vector error, less than t²/2 at positive t. The estimate controls back reaction of all 26 oscillator pairs without an occupation cutoff.

## Two independent electric receivers

On copies stopped after one count compare the signed mean with the lower held at 10 under free field propagation. For a remote seam r the [forced linear field equations](../joint_field/RANGE.md#a-phase-test-with-disjoint-receivers) give the difference

    ΔEᵣ = 3 ∫₀¹ Σᵢ Fᵣᵢ(1−t) ⟨dPᵢ/dt⟩ dt,
    F(s) = cos((s+1/2)θ) / cos(θ/2).

Only the terminal record is needed. On 6–20 and 34–73 both zeroth and first powers of K vanish in the two source columns. Expand F as I − Σ cⱼ Kʲ with the [positive coefficients and tail bound](../joint_field/RANGE.md#how-large-is-the-propagation-term). For c₂(s) = s(1+s)(1−s)(2+s)/24, the rational powers through 12 and the geometric remainder give on each receiver

    Σᵢ Fᵣᵢ ≥ .0148 c₂,      Σᵢ |Fᵣᵢ| ≤ .0223 c₂.

The cross column, B at 6–20 or A at 34–73, has magnitude at most .0008 c₂. Insert the current bounds, using j₀ ≥ 0 and j₀ ≥ 2(.785)²t − 3(.786)⁴t³. The integrals of c₂(1−t) times 1, t, t², t³ are 19/720, 17/1440, 11/1680 and 83/20160. With Iₙ denoting these integrals,

    ΔEᵣ ≥ 3[.0148(2(.785)² I₁ − 3(.786)⁴ I₃) − .0223 I₂/2] > .000217.

If only the opposite arm is enabled, the missing tip stays empty. Then |ΔEᵣ| ≤ 3 × .0008 × .786 × I₀ < .000050. Either single-arm omission therefore fails one of the two tests. A fixed disabled arm is the control. A random mixture of different active sets is outside that exclusion. With errors below .00008 on each **subtracted** mean, the bounds separate the joint prediction from either fixed omission at the corresponding receiver.

Any instantaneous sequence of charge exchanges on these two seams with their prescribed electric writes, unchanged flux and no extra circulation followed by one entire free step gives zero differences at these receivers. An additional local rearrangement after that step cannot change them. The split electric generator with one final magnetic update has the same zeros because the only electric sources are on A and B and K has both entries zero there. This is precisely the price in signal range of using the proposed simultaneous action. The full-count field response and calibrated material clock are essential to distinguishing these descriptions.

## Decision

On this finite trial a common energy, active matter and a propagating field coexist. The agreement of the field at free integer counts does not suffice for equivalence of the interacting laws. Use the two signed differences as a falsification test wherever the local record protocol can resolve them. A physical derivation still needs the choice of interpolation, simultaneous availability, locality on that protocol and calibration of duration. The three-address trial carries no proof of binding, rest mass, the global gauge group or gravitational response. Keep the registered rule and its controls.

[Manifest and replay](README.md#replay) · [Source](common.py). These are finite predictions for prepared measurements on Level 1 geometry. The numerical checks of the free response and algebra support the bounds. They are separate from direct measurements on a joint Collider kernel.
