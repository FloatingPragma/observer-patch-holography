import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Receiver angular contrast and a paired clock on the same accepted copies.
    The physical interpretation of the angular axes and clock is an open premise. -/
namespace V5World.LocalMetric

theorem cone {a b : ℝ} (positive : 0 < a^2+b^2) :
    (2*a*b/(a^2+b^2))^2 + ((a^2-b^2)/(a^2+b^2))^2 = 1 := by
  field_simp
  ring

theorem slow {r z : ℝ} (hr : 0 ≤ r) (clock : r^2 + z^2 = 1) :
    1-r ≤ z^2 ∧ 1-r = z^2/(1+r) := by
  constructor
  · have h : r ≤ 1 := by nlinarith [sq_nonneg z]
    nlinarith
  · apply (eq_div_iff (by linarith : 1+r≠0)).2
    linarith

/-- If the preselected reply rate is even under source reversal and its
    longitudinal imbalance has a finite linear response, the clock drop is
    bounded quadratically near zero. -/
theorem quadratic {r z t c : ℝ} (hr : 0 ≤ r) (clock : r^2+z^2=1)
    (bound : z^2 ≤ (t*c)^2) : 1-r ≤ t^2*c^2 := by
  rw [← mul_pow]
  exact le_trans (slow hr clock).1 bound

end V5World.LocalMetric
