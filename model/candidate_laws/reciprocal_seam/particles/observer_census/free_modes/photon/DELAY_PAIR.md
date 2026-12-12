# Can the same pulse travel in two independent polarizations on this camera?

**The 188 open loops cannot carry two orthogonal copies of the face 67 packet with identical free evolution and no mixing.** The six sending stations give a return score above 0.111327. For any two independent normalized channels with the same score and zero cross-response the ceiling is 0.107231. Even a match to within 0.001 in both strength and cross-response is excluded on this calibration.

This is a finite exclusion of one interpretation of the [counted packet](MATCHED.md). The camera may select a single polarization, mix polarizations, or omit comparisons needed for the three-dimensional reconstruction. The result does not rule out a photon in OPH. It rules out finding its two uncoupled copies by recombining these same free modes, even if the second send can use the entire opening. No physical momentum or limiting speed is assigned. The score of 3/5 and OW-29 Partial stand.

[Exact replay and bounds](delay_pair.py) · [31 return comparisons](delay_pair.json) · [Independent calculation and controls](delay_controls.py)

## What observers measure

Use the [same release and parked reference](QUANTUM.md) as the count experiment. Observer 1557806150 completes the charged circuit through 1557806857, 1557806859, 1557806856, 1557806148 and 1557806151, returning to the first station. Stop the bookings. Compare the outward electric reading on each successive seam with its parked reading and confirm the opposite sign at the other end. Sum the six differences in circuit order and divide by the initial sum of 18 electric thirds. Call the result y(t). Each endpoint counts its own free comparisons from release on the declared schedule. Pair by comparison count. This is a timing convention for the experiment.

At delay t use r(t) = [y(t) + y(t−1)]/2. This removes the offset between the electric and magnetic updates. The return score is Σ dₜ r(t) for 31 signed weights in the receipt, given in millionths with Σ |dₜ| = 1. The last comparison is 192. The score is a normalized correlation and need not be a probability. The replay checks the exact two-end records against a separate face recurrence at **all 192 delays**. It gives **0.11132734449**.

The weights were chosen on the model. We explored windows ending at 160, 192 and 224, linear combinations of cosine returns with total absolute weight at most one, and several possible exceptional lines. We kept the 192 window with a margin over 0.004 and rounded the weights before the exact check. The proof needs only these fixed coefficients. There is no claim of a shortest test or an independent fit to astronomical observations.

## Why an independent copy would have to pass

Suppose a free reconstruction encodes two orthogonal polarizations carrying the same momentum distribution, keeps that encoding fixed through the delay comparisons and advances both by the same phases. Each delayed overlap with the original channel is then identical for the two inputs. The overlap across the channels is zero, including its phase. Thus **every** linear combination of the even delay comparisons must act as a scalar when restricted by projection to the two inputs. This is a necessary consequence even though the comparison never reconstructs the momentum itself.

The [gauge paper](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L2050-L2065) gives this degeneracy for the free transverse action. The [Lean Maxwell composition](../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) uses a physical vector mode. Neither establishes that a bounded camera preserves both polarizations through reflections or leakage. The test specifically asks if the entire observed packet has this representation **inside the free camera dynamics**. It does not demand a second physical carrier behind every observer reading.

Let C be signed seam by face incidence for all 188 loops, K = CᵀC, X = I − K/18 and Tₜ the Chebyshev polynomial of the first kind. The charged circuit starts with E = 3C e₆₇ and zero magnetic difference. The declared update gives E₁ = 3C(I − K/9)e₆₇ and the two-step recurrence with middle coefficient 2X in face coordinates. The mean of successive values therefore gives Tₜ(X). For f = √K e₆₇ / √6 the measured score equals f†Hf, where

    H = Σ dₜ Tₜ(X) = Σ dₜ (Uᵗ + U⁻ᵗ)/2,
    U = X − i √(K − K²/36)/3.

The positive-frequency representation has one complex coordinate per loop. The exact root brackets put K strictly between 1.1I and 9I. U is unitary. Two real quadratures of one mode give one complex line. A phase rotation i × f has overlap of magnitude one with f. It cannot serve as an orthogonal input. Static electric backgrounds cancel in the parked difference. Restrict the claim to changing free modes.

For any orthonormal f,g their span contains a unit vector perpendicular to a top eigenvector of H. Its score is at most the second largest eigenvalue, counting multiplicity. If both scores equal s and the off-diagonal overlap f†Hg vanishes then every unit vector in the span has score s. More generally

    min(f†Hf, g†Hg) − |f†Hg| ≤ λ₂(H) < 0.107231.

This proves the exclusion without having to guess the second launch. A score mismatch of at most 0.001 and a cross-response at most 0.001 would force λ₂ above 0.109327. Even an additional 0.001 absolute error on the original normalized score leaves a contradiction. The weight sum propagates a uniform error on the normalized rim readings without amplification. This budget does not cover changes in the free evolution or calibration.

## Exact check and quantum weighting

The code factors the integer characteristic polynomial into square-free parts. Rational brackets of radius 10⁻¹⁰ around numerical guesses give exact sign changes exhausting each degree, 169 distinct roots with total multiplicity 188. The Chebyshev calculation bounds the derivative at order t by t² and propagates each rounding error by the second-kind polynomial bounded by t+1. The total error is below 2.049 × 10⁻⁷. Only the line at K eigenvalue 3.9108739697 within the stated radius can exceed the ceiling. The other 85 loops outside the sender's connected component were allowed throughout.

The calibrated one-quantum direction has a different weight. In the [displacement convention](QUANTUM.md) the modal squared weights are proportional to those of f divided by ν = √(K − K²/36). Free phases, including the wait to comparison 49, commute with H. The score becomes

    (f† H ν⁻¹ f) / (f† ν⁻¹ f).

To bound it exactly, expand 3ν⁻¹ = (I − R)⁻¹ᐟ² for R = I − ν²/9. The enclosure gives 0 ≤ R ≤ (8/9)I. The positive coefficients are at most one. After terms 0 through 159 the operator error is at most 9(8/9)¹⁶⁰. Since ‖H‖ ≤ 1 the same error bounds both scalar forms for 3ν⁻¹. The resulting ratio is **between 0.112297 and 0.112299**. The same obstruction applies to this predicted one-quantum packet. This calculation does not turn the 83.74% lower bound for that packet into a pure preparation or exclude alternative packets in the remaining weight.

## Controls and reproduction

An independent numerical calculation advances the complex amplitude one comparison at a time. A deliberately doubled instrument with two independent copies of U gives equal returns and zero cross-response. On the actual opening a synthetic orthogonal input interpolating the two extreme scores on f's complement gives the same return as f but a cross-response of 0.028547. The first control changes the instrument and the second allows arbitrary mathematical inputs. Neither is a new booked send.

The open link is a correspondence from observer records to a common three-dimensional momentum and its polarization transport. An account using changing local frames or different boundary conditions must predict the observed delay comparisons, including any mixing, and supply the independent polarization measurement. Increasing the number of launches on this fixed opening cannot produce the excluded pair.

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. In the [camera environment](QUANTUM.md#joint-simulation-and-verification) run `python3 -B delay_pair.py` to check the receipt and `python3 -B delay_controls.py` for the second calculation.
