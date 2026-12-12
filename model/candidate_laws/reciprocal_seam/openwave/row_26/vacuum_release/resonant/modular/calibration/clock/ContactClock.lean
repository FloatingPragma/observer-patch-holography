import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Scalar inference after the signed-contact transition probabilities.
The geometric weight in the last two lemmas is a separate hypothesis. -/
namespace OPH.ReciprocalSeam.ContactClock

open Real
noncomputable section

/-- Spectral ratio at the uniform opening, calibrated on the unit hand. -/
theorem line_ratio (flip plus minus : ℝ)
    (f : flip = 1/3) (p : plus = 2/3) (m : minus = 8/15) :
    log ((2*flip+(plus-minus))/(2*flip-(plus-minus))) = log (3/2) := by
  rw [f,p,m]
  congr 1
  norm_num

/-- Equal visibility of all three pair classes recovers the complete
odd probability, including the quiet pairs' contribution to the baseline. -/
theorem odd (quiet one four : ℝ) :
    (1 - ((2/3)*(quiet+one+four))/(2/3))/2 =
    (1-quiet-one-four)/2 := by ring

/-- Moving just the lower to the opposite sign gives a false response on
the equal-work comparison. Here one and four are summed swap contrasts. -/
theorem control (one four : ℝ) (equalWork : one+four=0) :
    -((2/3)*one+(1/3)*four)/(2*(8/15)) = (5/16)*four := by
  have h : one = -four := by linarith
  rw [h]
  ring

/-- On the two measured directions the mean temporal weight must agree
with the line calibration, and the separate dressing term must vanish. -/
theorem test (E Z exposure dressing : ℝ) (he : E ≠ 0) (hz : Z ≠ 0) :
    (π*exposure*E = log (3/2)*E ∧ dressing*Z=0) ↔
    (exposure=log (3/2)/π ∧ dressing=0) := by
  rw [eq_div_iff pi_ne_zero, mul_comm exposure π]
  exact ⟨fun h => ⟨mul_right_cancel₀ he h.1, (mul_eq_zero.mp h.2).resolve_right hz⟩,
    fun h => ⟨by rw [h.1], by rw [h.2, zero_mul]⟩⟩

/-- With nonnegative hand rates and a central kernel maximum, the
unweighted mean radial exposure cannot be below the derived threshold. -/
theorem radial_lower_bound (u z : Fin 5 → ℝ) (hu : ∀ i, 0 ≤ u i)
    (h : π*((∑ i, u i*(1-(z i)^2))/5) = log (3/2)) :
    log (3/2)/π ≤ (∑ i, u i)/5 := by
  rw [← h, mul_div_cancel_left₀ _ pi_ne_zero]
  have hle : (∑ i, u i*(1-(z i)^2)) ≤ ∑ i, u i := by
    apply Finset.sum_le_sum
    intro i _
    have := mul_nonneg (hu i) (sq_nonneg (z i))
    nlinarith
  linarith

assert_no_sorry line_ratio
assert_no_sorry odd
assert_no_sorry control
assert_no_sorry test
assert_no_sorry radial_lower_bound
#print axioms radial_lower_bound
end
end OPH.ReciprocalSeam.ContactClock
