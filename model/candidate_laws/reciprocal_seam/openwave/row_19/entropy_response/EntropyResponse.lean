import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.EntropyResponse

/-- Conditional meter means in word order 00, 01, 10, 11. Both marginals are fair. -/
noncomputable def mean (a b c d q : ℝ) : ℝ := (q * (a + d) + (1 - q) * (b + c)) / 2

theorem opposite_contrasts (a b c d q h : ℝ) :
    (mean a b c d (q-h) - mean a b c d q) +
    (mean a b c d (q+h) - mean a b c d q) = 0 := by
  unfold mean
  ring

/-- If the two meter contrasts are fitted to the same entropy contrast t,
their combined absolute error is at least twice its magnitude. -/
theorem common_target_error (left right t eL eR : ℝ)
    (mirror : left + right = 0)
    (hL : |left - t| ≤ eL) (hR : |right - t| ≤ eR) :
    2 * |t| ≤ eL + eR := by
  rcases (abs_le.mp hL) with ⟨l0, l1⟩
  rcases (abs_le.mp hR) with ⟨r0, r1⟩
  rcases le_total 0 t with ht | ht
  · rw [abs_of_nonneg ht]
    linarith
  · rw [abs_of_nonpos ht]
    linarith

theorem entropy_drop_positive : 0 < Real.log (27 / 16 : ℝ) / 4 := by
  have h : (1 : ℝ) < 27 / 16 := by norm_num
  exact div_pos (Real.log_pos h) (by norm_num)

end ReciprocalSeam.EntropyResponse
