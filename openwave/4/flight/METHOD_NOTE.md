# From the released circuits to two terminal comparisons

**Scope**: One prepared radiative quantum on the complete Level 1 component, observer 0, for the declared construction and ideal instruments. All conclusions are conditional on the [premises](PREMISES.md).

[Replay](headline.py) · [Written counts](data/readings.json) · [Original derivation](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_04/quantum_flight/PROOF.md) · [Lean](Flight.lean)

## The measured preparation

Use the [area-weighted step](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) and the [earlier oscillator construction](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/NOTES.md). The [area identity](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/Lean/Screen/AreaWeightedFaceStep.lean) bounds the squared frequencies by 9. The [translation result](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/Lean/Geometry/FreeEvolutionPersistence.lean) for an assigned Lorentz module does not identify this excitation. We check the finite step directly instead.

Let C contain the signed seam readings of unit face circuits, A the diagonal face areas, U = C A⁻¹ᐟ² V, with V the orthonormal positive eigenvectors of A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ² and k their eigenvalues. Drop the null flux, which carries no circulation. For each column use x = UᵀE/k and p = VᵀA⁻¹ᐟ² Φ, with Φ = A B. The c4 bracket gives a canonical pair. Opposite outward readings use a common orientation. The two recurrences on the signed measurements are

    p' = p − h k x
    x' = x + h p'
    ν² = k(1 − h² k/4)
    b = [νx + i(p − hkx/2)] / √(2κν)
    b' = (1 − h²k/2 − i hν)b .

The last multiplier has modulus one for 0 < h²k < 4. The calculation uses h = 1/3, κ = 18. It is essential to use the symmetric momentum. Under the c4 implementer the annihilation operator therefore rotates with no creation part. Each number operator b†b is invariant. On the finite-mode Fock basis every occupation word changes only by a phase. By density this preserves every total-number probability. A single-particle vector f follows the corresponding diagonal rotation. In particular the projection onto **one in f and vacuum elsewhere** is carried to that same test in the rotated f. This holds at every integer comparison available to the named observers. It requires neither a uniform spatial profile nor equal frequencies. No physical seconds or infinite record horizon follow.

An electric write J at fixed flux increments x by UᵀJ/k before the step. The two route programs give coherent amplitudes a and b in the same c5 basis (hereafter b denotes the second route). The old aperture uses the matched displacement origin. On Level 1 we retain the full a and b. Put s = ‖a−b‖²/4, r = exp(−2s), t = Im(a†b). In a separate phase scan the controller chooses destructive interference. It cancels any route action phase and the overlap phase t. Thus the selected vector is

    (|a⟩ − exp(−it)|b⟩) / √Z,     Z = 2(1−r).

The unconditional probability of that result is Z/4. The other port has probability 1−Z/4. The one-particle component is

    w = [exp(−‖a‖²/2)a − exp(−it−‖b‖²/2)b] / √Z .

Its squared norm gives the calculated one-quantum probability. Only the centered case b = −a simplifies to s/sinh(s). The detector template comes from the difference of the signed fields on calibration copies. Advance the real electric and flux recurrences and normalize their complex quadrature vector. This makes a prediction for the second detector, independent of either terminal bank. The separate shape diagnostic uses the squared components of U diag(k⁻¹ᐟ²) acting on the normalized direction. These sum to one since UᵀU = diag(k). They need a collective reconstruction.

## The unrestricted detector inference

A balanced passive splitter takes each creation operator to the sum of two output creators divided by √2. With a vacuum in the second input, all n ≥ 1 excitations take the same side with probability 2¹⁻ⁿ. This holds for arbitrary superpositions of mode assignments since the all-left and all-right terms preserve their inner products, up to the common factor. Threshold detection is diagonal in total number. If neither port clicks with probability D and both click with probability B, then

    P(N = 1) ≥ 1 − D − 2B.

For simulation a null test on a fraction z of the radiation gives

    [exp(−z‖a‖²) + exp(−z‖b‖²) − 2r Re exp(−z a†b)] / Z.

Use z = 1 and 1/2 for D and a single silent side. Their difference is one specified side alone. Reversing the sign and replacing Z by 2(1+r) tests the other herald. Dropping the cross term and dividing by two tests an unread path record. Efficiency scales z. The statistics require all radiative modes, the known optical origin, no false counts and the specified efficiency.

## A separate detector identifies the packet

For any normalized receive direction f use the dimensionless quadrature Xφ with vacuum variance 1/2. Uniformly randomize the phase. Weyl orthogonality with the one-quantum projector gives

    P(N_f = 1) = ∫₀^∞ ρ exp(−ρ²/4)(1−ρ²/2) ⟨cos(ρ Xφ)⟩φ dρ.

Equivalently, on number n the angular average is exp(−ρ²/4)Lₙ(ρ²/2), and the resulting integral is the Laguerre inner product with L₁. Random phase removes off-diagonal terms. No bound on occupation of the other modes is needed. Draw ρ with density proportional to the absolute weight, whose integral is W = 2(4 exp(−1/2)−1). Emit a ±1 sign with conditional mean the cosine times the weight sign. The mean sign times W is the desired marginal. This is a commissioned quadrature measurement with a calibrated phase reference.

The simulator integrates the sign law before drawing aggregate binomial counts. With y = ρ²/2 a path pair contributes the real part of J₀(2√(y z)), where z = (a†f)(f†b), weighted by exp(−y)(1−y). Use the two diagonal pairs and the two cross terms above. The integral equals Re[z exp(−z)] by the Bessel series. The 32-node integration checks this separately for each setting. The received packet and the total count commute. Consequently

    P(N = N_f = 1) ≥ P(N_f = 1) − 2B.

The posted joint estimate uses the slightly weaker sum of the two lower bounds minus one. The pattern test alone would admit further quanta in other modes. The splitter alone would accept a different single quantum.

Each of six settings has its own 2²⁸ attempted launches per wait and source. The selector and output are sampled from their exact marginal laws with seed 2026121204. The conditional binomial intervals use equal-tail Clopper–Pearson limits with tail .01/(67 × 6 × 7 × 2), covering the two splitter events and five signs over all launches and waits tested in the six banks. Bounds cover simulated counting uncertainty, not model error. In the receipt, split counts are neither, left, right, both. Each quadrature row stores positive signs, lower and upper probabilities, then selected preparations. Order is moving, original, backward, first seam, disjoint seam. The overlap vector instead gives original, backward, launch rim, first seam, disjoint seam. The two signed entries give the raw arm differences on the named seams in ascending address orientation.

## A control that destroys single occupancy

Omit one electric return while keeping the magnetic impulse. Then p changes by −hkx at fixed x. Set g = hk/(2ν) and let X have vacuum variance 1/2. This is the shear exp(−igX²) in each mode. Its annihilation coefficients are μ = 1−ig and β = −ig. For a coherent input a, the transformed vacuum amplitude up to a phase common to both arms is

    V(a) = ∏ |μ|⁻¹ᐟ² exp[−(‖a‖² + Σ conjugate(β/μ) a²)/2] .

This follows by integrating the vacuum Gaussian with the shear phase. The one-quantum amplitude is V(a) a/conjugate(μ) componentwise, from the first moment of the same integral. Combine the two paths with their original phase and normalization. All subsequent ordinary steps preserve the changed one-quantum probability. The supplementary centered ceiling uses |β/μ| ≤ 1 and |μ| ≥ 1. A material quiet rule cannot force this result.

## Scope of the formal checks and code

The [source module](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_04/quantum_flight/Flight.lean) is included byte for byte as [Flight.lean](Flight.lean). In namespace `ReciprocalSeam.OW04.Flight`, [step](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_04/quantum_flight/Flight.lean#L15) uses v = ν and the measured mode coordinates. [rotation](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_04/quantum_flight/Flight.lean#L31) takes a = νx and b = p − hkx/2. For n = m + 2 incoming quanta, [both](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_04/quantum_flight/Flight.lean#L37) bounds the conditional double-click probability. For [packet](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_04/quantum_flight/Flight.lean#L46), empty, one and many partition total number. The double-click bound controls many. The event of one in the selected mode is contained in exclusive occupancy or many. The reported union bound is weaker by the empty term before clipping. The oscillator representation, reduction to modes, beam splitter model, Laguerre integral, Gaussian shear and connection to sampled counts have the arguments above. The four formal lemmas cover the stated scalar identities and inequalities only.

Optional verification from the repository root with its Lean environment available

```sh
(cd Lean && lake env lean -DwarningAsError=true -j1 ../openwave/4/flight/Flight.lean)
```

| Calculation | In [headline.py](headline.py) |
| --- | --- |
| Released enrollment, reciprocal darts, curl C, areas A | `inputs`, `chart`. Traverse the next port after the reverse port. Also connect the two darts at every missing seam. Connected components give the merged faces in first-dart order. |
| Eligible loops and J | `rims`, `launch`. For these swaps a retained charge difference gives precisely the oriented electric increment. Every occupied position on a route is the same +1 unit. Distinct labels on the parked spectators never move. The replay checks charges. The source also checks labels. |
| k, V, U, ν, a and b | `verify`, `mode` from the two real histories. Divergence-free projection discards the initial gradient. Real calibration and complex propagation agree at 154 counts. |
| r, Z, w, ports, omission and sign prediction | `verify`, `ports`, `shear`, `count`. Compare the analytic Bessel integral to the source through exact seeded count reproduction. |
| Bounds | `check_counts`, with the inverse regularized incomplete beta function. Exact equality for integers. Absolute tolerances 2 × 10⁻⁹ on numeric comparisons, 1.1 × 10⁻¹⁰ or tighter on rounded bounds. |

Only `hashlib`, `json`, `pathlib`, NumPy and SciPy are imported for this standalone replay. There are no reviewer or research imports. The archived complete small sphere supplies the wiring. Counts were freshly modeled on this wiring. The replay omits the supplementary centered three-face apparatus and any physics beyond the stated construction.
