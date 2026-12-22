import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.XPooledWork

/-- Pooling orthogonal routes retains their diagonal contributions.
A unit relative phase cannot change an outcome of that meter. -/
theorem pooled_route_phase {phase : ℂ} (unit : Complex.normSq phase = 1)
    (first second : ℂ) :
    Complex.normSq first + Complex.normSq (phase * second) =
      Complex.normSq first + Complex.normSq second := by
  rw [Complex.normSq_mul, unit, one_mul]

/-- The before and after record on a complete rung shell identifies the
material increment with the signed store debit on that event. -/
theorem paid_before_after {before after charged remaining gap : ℝ}
    (shell : before + charged = after + remaining) :
    gap * (after - before) = gap * (charged - remaining) := by
  have recorded : after - before = charged - remaining := by linarith
  rw [recorded]

/-- Symmetric one-rung and two-rung outcomes can give nonzero gross work
while the signed mean vanishes on the pooled record. -/
theorem even_store_records_zero_signed_mean (single double : ℝ) :
    (-2) * double + (-1) * single + single + 2 * double = 0 := by
  ring

/-- Keeping the initial orbital reading suppresses cross terms between
different incoming lines even when the final analyzer is identical. -/
theorem kept_initial_line_removes_cross_term (a b : ℂ) :
    Complex.normSq (a+b) - (Complex.normSq a + Complex.normSq b) =
      2 * (a * star b).re := by
  rw [Complex.normSq_add, starRingEnd_apply]
  ring

end OPH.MamenasVisser.XPooledWork
