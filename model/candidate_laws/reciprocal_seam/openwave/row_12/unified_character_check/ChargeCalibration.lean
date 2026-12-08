import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.Range
import Mathlib.Tactic

namespace ReciprocalSeam.FractionalCharacter

/-- On a colour-invariant three-plus-two code, the neutral upper and unit
lower calibration determine the colour reading if the generator is traceless.
The source reconstruction checks those premises on the twelve native currents. -/
theorem colour_charge_from_trace (colour unit : ℝ)
    (trace_zero : 3 * colour + 0 - unit = 0) : colour = unit / 3 := by
  linarith

theorem calibrated_colour_charge (colour : ℚ)
    (trace_zero : 3 * colour + 0 - 1 = 0) : colour = 1 / 3 := by
  linarith

/-- The frame moments give colour reading 4*alpha and weak readings
-6*alpha plus or minus 2*beta. Calibrating only the two weak references predicts
the colour value without fitting a colour datum. -/
theorem colour_charge_from_weak_references (alpha beta unit : ℝ)
    (upper : -6 * alpha - 2 * beta = 0)
    (lower : -6 * alpha + 2 * beta = -unit) :
    4 * alpha = unit / 3 := by
  linarith

/-- Every negative programme exposure is implemented as 2*pi-theta.
Thus total exposure is an offset plus theta times the sum of signs.
Matching it at two unequal strengths forces that sign sum to vanish. -/
theorem matched_clock_sign_balance (signSum offset first second : ℝ)
    (different : first ≠ second)
    (same_clock : offset + signSum * first = offset + signSum * second) :
    signSum = 0 := by
  have product_zero : signSum * (first - second) = 0 := by nlinarith
  rcases mul_eq_zero.mp product_zero with h | h
  · exact h
  · exact False.elim (different (sub_eq_zero.mp h))

/-- On the complete five-stock return banks, the exact native determinant
gives tangent trace -2 times the sum of signs. Together with the independent
matched-clock task, this fixes the colour ratio after weak calibration. -/
theorem colour_charge_from_bank_clock (colour unit signSum offset first second : ℝ)
    (different : first ≠ second)
    (same_clock : offset + signSum * first = offset + signSum * second)
    (native_trace : 3 * colour + 0 - unit = -2 * signSum) :
    colour = unit / 3 := by
  have balanced := matched_clock_sign_balance signSum offset first second different same_clock
  apply colour_charge_from_trace
  linarith

/-- Assigning a full weak unit to each colour preserves colour degeneracy but
violates the source's trace condition. It is a changed law, not the same calibration. -/
theorem whole_colour_changes_trace (unit : ℝ) (nonzero : unit ≠ 0) :
    3 * unit + 0 - unit ≠ 0 := by
  intro h
  apply nonzero
  linarith

/-- The overlapping indices of an N-term window and a shift by k are exactly
0 through N-k-1. No cyclic wrapping occurs. -/
theorem overlap_indices (N k j : ℕ) :
    j ∈ Finset.range (N - k) ↔ j + k < N := by
  simp only [Finset.mem_range]
  omega

/-- A normalized finite coherent window retains its visibility factor.
Here z is the one-step phase in the chosen translation orientation. -/
theorem finite_window_character (N k : ℕ) (z : ℂ) :
    (∑ _j ∈ Finset.range (N - k), z ^ k) / (N : ℂ) =
      ((N - k : ℕ) : ℂ) / (N : ℂ) * z ^ k := by
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  ring

theorem eight_term_visibilities :
    ((8 - 1 : ℕ) : ℚ) / 8 = 7 / 8 ∧
    ((8 - 3 : ℕ) : ℚ) / 8 = 5 / 8 := by
  norm_num

end ReciprocalSeam.FractionalCharacter
