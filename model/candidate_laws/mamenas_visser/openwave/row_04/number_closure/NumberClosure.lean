import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

open scoped BigOperators

namespace OPH.MamenasVisser.NumberClosure

/-- The tracial challenge bounds every nonnegative term in its finite leakage sum. -/
theorem mass_bound {ι : Type*} [Fintype ι] (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i)
    (i : ι) (d p : ℝ) (h : ∑ j, w j = d * p) : w i ≤ d * p := by
  rw [← h]
  exact Finset.single_le_sum (fun j _ => hw j) (Finset.mem_univ i)

/-- The recurrence after a single native isometry bounds loss of amplitude after m bookings. -/
theorem leakage_amplitude (a : ℕ → ℝ) (step : ℝ) (zero : a 0 = 0)
    (visit : ∀ n, a (n+1) ≤ a n + step) (m : ℕ) : a m ≤ (m:ℝ)*step := by
  induction m with
  | zero => simp [zero]
  | succ k ih =>
    have h := visit k
    push_cast
    linarith

end OPH.MamenasVisser.NumberClosure
