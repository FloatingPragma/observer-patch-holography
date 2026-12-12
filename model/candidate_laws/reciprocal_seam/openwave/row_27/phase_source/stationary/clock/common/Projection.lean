import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.RimLight

/-- Free second-order propagation of the protected projection with arbitrary
added currents, each with zero projection. No limit or small-current premise. -/
theorem protected_projection (x y a : ℕ → ℝ)
    (h₀ : x 0 = y 0) (h₁ : x 1 = y 1)
    (left : ∀ n, x (n+2) = 4/3 * x (n+1) - x n + a n)
    (right : ∀ n, y (n+2) = 4/3 * y (n+1) - y n)
    (zero : ∀ n, a n = 0) (k : ℕ) : x k = y k := by
  have aux : ∀ n, x n = y n ∧ x (n+1) = y (n+1) := by
    intro n
    induction n with
    | zero => exact ⟨h₀,h₁⟩
    | succ n ih =>
      refine ⟨ih.2, ?_⟩
      rw [left n, right n, ih.1, ih.2, zero n, add_zero]
  exact (aux k).1

/-- Common scale plus one independently identified response direction. -/
theorem read_rate (b d c s : ℝ) (hb : b = c+s) (hd : d = c) :
    c = d ∧ s = b-d ∧ (b+d)/2 = c+s/2 := by
  exact ⟨hd.symm, by linarith, by linarith⟩

/-- If a second common interaction is allowed the separation fails. -/
theorem ambiguity (c s u r : ℝ) :
    (c+r)+s+(u-r) = c+s+u ∧ (c+r)+(u-r) = c+u := by
  constructor <;> ring

assert_no_sorry protected_projection
assert_no_sorry read_rate
assert_no_sorry ambiguity
end OPH.RimLight
