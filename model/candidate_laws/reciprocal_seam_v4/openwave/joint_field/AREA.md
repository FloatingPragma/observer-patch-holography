# What can observers measure about the dependence on area?

[Joint action](ACTION.md) · [Four electric acquisitions and one prediction](area.json) · [Reconstruction](area.py) · [Checks](test_joint.py)

**The same source that moves the charge changes a measurable derivative of the field generator.** This is a response to a setting in the simulation. The converse question concerns a response of the geometry to the source.

## The quantity

Vary just one inverse area w_f = 1/A_f in the final magnetic factor of the fourth comparison, with all earlier operations, the preparation, the flux variables and the clock held fixed. Its contribution to i U†∂U/∂w_f is χ Φ_f² transported to the input of that comparison. This follows because the fluxes commute. The flux is unchanged by that final factor. Equivalently this is the negative derivative of the generator term in the Lagrangian at fixed amplitudes. Subtract a reference with the lower held at 10. Define

    P_f = χ Δ⟨Φ_f²⟩,       P = Σ_f w_f P_f.

P gives the change of the generator for a common fractional change of the inverse areas. All 27 P_f are recovered below. This is a derivative at fixed chart incidence in the specified action and flux convention. It does not fix an arbitrary field-independent term in the generator. The parked control keeps the two strict alternatives at their original addresses while allowing their fields to evolve from the opening onward.

| Four comparisons, then hold all charges | P in native units | Predicted transverse electric second moment excess after four more free steps |
|---|---:|---:|
| Strict pair released | .03701303 | 3.403571 |
| Upper replaced by a vacancy | .04158623 | 3.773137 |
| Strict pair held throughout | .01618509 | 1.223297 |

The last column is the sum over the 26 nonzero field modes. The parked control already produces a nonzero signal. Relative to that matched control, release adds .020828 to P. The direct check advances both parked charge words in the original seam and face variables from the initial write.

## A detector using electric records alone

Use the Level 1 component of observer 0. On each copy the owners compare all 105 signed electric values at just one chosen count. Average products from the same comparison, keeping their signs. Different terminal counts use different copies. Hold exchanges after count four. Allow the original source-free field operation for 0, 1, 2 or 3 more counts. Use the [independent field calibration](../../research/observer_clock/WEIGHTS.md) and the supplied incidence and calendar. Set aside the fourth further count for prediction.

Put N = h C A⁻¹ᐟ². For its nonzero singular directions write N = U diag(√λ) Vᵀ. The 26 positive λ are distinct and below one on this chart. Use Y = UᵀE and Z = Vᵀ A⁻¹ᐟ²Φ. The central flux sum is fixed to zero. Other central electric directions do not enter the formula. Reset the *index* t to zero at the terminal reading of the release. By the free field operation, on each axis

    Y₁ = (1−λ)Y₀ + √λ Z₀
    Yₜ₊₂ = d Yₜ₊₁ − Yₜ,       d = 2−λ.

All reported products at a common count commute. For mixed counts use the symmetric product, inferred from the equations, without intervening measurements. Write S,T,U₂,U₃ for the four measured second-moment matrices of Y, with the same reference subtracted throughout. For indices i,j put a = dᵢ, b = dⱼ, and x,y for the excess symmetric products of (Y₀ᵢ,Y₁ⱼ) and (Y₁ᵢ,Y₀ⱼ). Then, entry by entry,

    p = S + ab T − U₂                  = b x + a y
    r = ab S + (a²−1)(b²−1) T − U₃   = a(b²−1)x + b(a²−1)y
    (a²−b²)x = p b(a²−1) − r a.

The [last identity](Records.lean) fixes x off the diagonal. On the diagonal x = p/(2a). Use Z₀ = (Y₁+(λ−1)Y₀)/√λ, component by component. Transform its excess symmetric second moments back by A¹ᐟ²V to recover the 27 face squares. Predict the held records using Y₄ = (1−d²)Y₀ + (d³−2d)Y₁. The solver compares every predicted entry to a direct propagation and compares the full inferred Z matrix to the flux insertion, with absolute tolerance 3 × 10⁻¹⁰.

The [data](area.json) give all five lower triangles in row order, sorted by increasing λ with each electric axis positive at its largest absolute entry. The [electric-only replay](test_joint.py) reads those values independently of the amplitude vectors. The simulation evaluates second moments by normal ordering, including the missing raising contribution at the occupation cutoff. C5 vacuum fluctuations cancel in the subtraction. The displacement of the held reference must also be subtracted.

## Why a fourth acquisition helps

The total P needs only diagonal terms. Three acquisitions suffice for it. A bound ε on each acquired diagonal excess in the calibrated axes gives less than .493 ε error in P by summing the absolute coefficients

    χ/λ × ( (λ−1)² + (λ−1)/d,  1+(λ−1)d,  (1−λ)/d ).

Local responses depend on cross terms. For the two lowest modes, add random coherent offsets to (Y₀,Y₁) with identity diagonal covariance blocks. Compare zero upper-right block with X = [[0,d₁],[−d₂,0]]/4, indexing these axes 1 and 2. The lower-left block is Xᵀ. Both covariances are positive and can be realized by classical mixtures of displacements. The first three excess matrices agree. The fourth cross term differs by .0199531 and P₀ by .000173671. This establishes the need for the extra reading within this consecutive electric protocol for unrestricted incoming correlations. The local inverse contains differences of squared frequencies. The .493 error factor applies only to the total, with the calibration fixed.

## Numerical scope

The [occupation estimate](ACTION.md#error-from-the-occupation-cutoff) gives vector error below 1.407 × 10⁻⁶ at cap nine. It also bounds the norm of (number + 2) on either unit vector by W = exp(R²)√(R⁴+5R²+4), by summing the squared sector majorants. Use R = .545. On a terminal quadrature with mean displacement m and creation coefficient norm s, the squared quadrature applied to either vector has norm at most

    m² + 2|m|s(R+√(1+R²)) + 4s² W.

Each of the four quadratic ladder products costs at most s² W. For either moving launch at the terminal magnetic factor the displacement is that of the free reference in the translated coordinates. All effects of the charge history are in the evolving amplitudes. For normalized flux modes the sum of these bounds is below 7800. For a single physical face it is below 980. The calculation checks both limits using the source axes. Multiply by twice the vector allowance and χ to get errors below .00021 on P and .000026 per P_f. The polynomial error within the cutoff is negligible at this rounding. Caps six and nine agree to 10⁻⁸ on these derivatives. Small individual differences below the allowance are unresolved. These are truncation and consistency checks, excluding sampling, calibration and floating-point certification.

## What remains for a spacetime action

The comparison determines the dependence of one term on the chart settings. The chosen chart never moves. Identifying P_f with spacetime stress by definition would build in a missing premise. A decisive test would vary a measured source on the same surveyed region, independently recover elapsed times, ranges and area changes, and predict held readings with a common normalization including exchange and switching work. The [regional OPH implication and Lean hypotheses](../../research/observer_clock/ACTION.md#4-what-a-spacetime-action-would-require) specify the subsequent stress, entropy, area and refinement checks. No gravitational normalization or effective spacetime volume law has been inferred from these 27 derivatives.
