import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The independent central reading reduces the conditional electric
variance. All variances here are divided by nine. -/
namespace ReciprocalSeam.RimRestriction
set_option autoImplicit false

theorem conditional (a u v c w : ℝ)
    (ha : a*v = c) (hw : w = u-a*c) :
    u - 2*a*c + a^2*v = w ∧ (u-w)*v = c^2 := by
  constructor <;> rw [hw]
  · linear_combination a * ha
  · linear_combination c * ha

theorem improvement (u v c w : ℝ)
    (hv : 0 < v) (hi : v < 45/2) (hc : 3/10 < c)
    (hs : (u-w)*v = c^2) : 1/250 < u-w := by
  by_contra! h
  nlinarith [mul_le_mul_of_nonneg_right h hv.le]

/-- The modular coefficient times the trace factor. The second factor
increases by at least a/u minus a/U. -/
theorem score_gain (small large s t : ℝ)
    (hs : 0 < s) (ht : 1/5000 < t-s)
    (h1 : 5 < small) (h2 : small ≤ large) :
    1/4000 < large*t/4-small*s/4 := by
  nlinarith [mul_le_mul_of_nonneg_right h2 hs.le,
    mul_pos (show 0 < large-5 by linarith) (show 0 < t-s by linarith)]


/-- A central statistic with the identical probability vector on
both arms has exactly zero variation, regardless of edge price. -/
theorem center (p q k : ℝ) (h : p=q) : (p-q)*k = 0 := by rw [h]; ring

/-- Free phase sensitivity on an equal-work launch. The coefficients
s and t are 36/b and 1/t_magnetic in the observer calibration. -/
theorem launch_gap (s t p : ℝ)
    (hp : 5 < p) (hs : s ≤ 36/(33/2)) (ht : 1/(441/200) ≤ t) :
    17 < p/36 * ((114:ℝ)^2*t-(38^2*s+76^2*t)) := by
  have hi : 17*36/5 < 114^2*t-(38^2*s+76^2*t) := by linarith
  nlinarith [mul_pos (show 0 < p-5 by linarith)
    (show 0 < 114^2*t-(38^2*s+76^2*t) by linarith)]

assert_no_sorry launch_gap
assert_no_sorry conditional
assert_no_sorry improvement
assert_no_sorry score_gain
assert_no_sorry center
end ReciprocalSeam.RimRestriction
