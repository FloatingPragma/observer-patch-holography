import Mathlib.Analysis.CStarAlgebra.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Nearby projections of records almost commute

WHAT IS READ.  A C⋆-ring `A` (for example the matrices with the operator norm).  Two records
`Ra` and `Rb`: star projections that commute, as the records of one observer do (part (a) of the
proposition "Records are read again with certainty").  Two star projections `Pa` and `Pb` with
`‖Pa - Ra‖ ≤ δ` and `‖Pb - Rb‖ ≤ δ`.

WHAT IS ASSUMED.  The proof uses that `Ra` and `Pb` are star projections (so their norms are at most
`1`, `IsStarProjection.norm_le`) and that the records commute.  Nothing is assumed of `Rb` and `Pa`
beyond the distances.

WHAT IS PROVED (part (c) of the proposition, first claim).
* `norm_commutator_le`: `‖X * Y - Y * X‖ ≤ 2 * (‖X‖ * ‖Y‖)`.
* `near_records_commute`: `‖Pa * Pb - Pb * Pa‖ ≤ 4 * δ`.

The second claim of part (c), the bound `ε + δ` on probabilities for states at trace distance
`ε`, is proved in `EventAlgebra/RecordProbability` (`record_probability_close`), with the trace
norm in its dual form.
-/

namespace OPH.RecordStability

variable {A : Type*} [NormedRing A] [StarRing A] [CStarRing A]

omit [StarRing A] [CStarRing A] in
/-- The commutator of two elements is at most twice the product of their norms. -/
theorem norm_commutator_le (X Y : A) : ‖X * Y - Y * X‖ ≤ 2 * (‖X‖ * ‖Y‖) := by
  calc ‖X * Y - Y * X‖ ≤ ‖X * Y‖ + ‖Y * X‖ := norm_sub_le _ _
    _ ≤ ‖X‖ * ‖Y‖ + ‖Y‖ * ‖X‖ := add_le_add (norm_mul_le _ _) (norm_mul_le _ _)
    _ = 2 * (‖X‖ * ‖Y‖) := by ring

/-- **Nearby projections of records almost commute.**  If the records `Ra` and `Rb` commute, `Ra`
and `Pb` are star projections, and `‖Pa - Ra‖ ≤ δ` and `‖Pb - Rb‖ ≤ δ`, then
`‖Pa * Pb - Pb * Pa‖ ≤ 4 * δ`. -/
theorem near_records_commute {Ra Rb Pa Pb : A} (hRa : IsStarProjection Ra)
    (hPb : IsStarProjection Pb) (hR : Ra * Rb = Rb * Ra) {δ : ℝ} (ha : ‖Pa - Ra‖ ≤ δ)
    (hb : ‖Pb - Rb‖ ≤ δ) : ‖Pa * Pb - Pb * Pa‖ ≤ 4 * δ := by
  have e : Pa * Pb - Pb * Pa = ((Pa - Ra) * Pb - Pb * (Pa - Ra))
      + (Ra * (Pb - Rb) - (Pb - Rb) * Ra) + (Ra * Rb - Rb * Ra) := by noncomm_ring
  rw [e, hR, sub_self, add_zero]
  have hδ : 0 ≤ δ := (norm_nonneg _).trans ha
  have n1 : ‖Pa - Ra‖ * ‖Pb‖ ≤ δ * 1 :=
    mul_le_mul ha (IsStarProjection.norm_le Pb hPb) (norm_nonneg _) hδ
  have n2 : ‖Ra‖ * ‖Pb - Rb‖ ≤ 1 * δ :=
    mul_le_mul (IsStarProjection.norm_le Ra hRa) hb (norm_nonneg _) zero_le_one
  calc ‖((Pa - Ra) * Pb - Pb * (Pa - Ra)) + (Ra * (Pb - Rb) - (Pb - Rb) * Ra)‖
      ≤ ‖(Pa - Ra) * Pb - Pb * (Pa - Ra)‖ + ‖Ra * (Pb - Rb) - (Pb - Rb) * Ra‖ := norm_add_le _ _
    _ ≤ 2 * (‖Pa - Ra‖ * ‖Pb‖) + 2 * (‖Ra‖ * ‖Pb - Rb‖) :=
      add_le_add (norm_commutator_le _ _) (norm_commutator_le _ _)
    _ ≤ 2 * (δ * 1) + 2 * (1 * δ) := by linarith
    _ = 4 * δ := by ring

end OPH.RecordStability

assert_no_sorry OPH.RecordStability.norm_commutator_le
assert_no_sorry OPH.RecordStability.near_records_commute

#print axioms OPH.RecordStability.near_records_commute
