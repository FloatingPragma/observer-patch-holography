import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Precision

/-- A common unknown positive scale in the inverse square roots cancels
from the two-channel angular contrast. -/
theorem common_scale {u v w C : ℝ} (h : u+w = 2*v*C) (k : ℝ) :
    k*u+k*w = 2*(k*v)*C := by rw [← mul_add, h]; ring

/-- When both end readings are scaled by the same factor and the middle by
another, the ratio bound is attained. This is the sharp separation threshold
for the scalar statistic. -/
theorem threshold {a b e : ℝ} (positive : 0 < a+b) :
    b*(1+e) < a*(1-e) ↔ e < (a-b)/(a+b) := by
  rw [lt_div_iff₀ positive]
  constructor <;> intro <;> linarith

/-- Here r is the multiplicative radius sqrt((1+e)/(1-e)).
A common measured contrast cannot be in the two disjoint ranges. -/
theorem separate {a b r m : ℝ} (hr : 0 < r) (gap : b*r^2 < a)
    (lo : a ≤ m*r) (hi : m ≤ b*r) : False := by
  nlinarith [mul_le_mul_of_nonneg_right hi hr.le]

/-- Write u = cosh(h/2). This removes the double angle in the
comparison of a fixed area and its fourfold alternative. -/
theorem pitch {u e : ℝ} (he : e < 1) :
    u*(1+e) < (2*u^2 - 1)*(1-e) ↔
    1 + u*(1+e)/(1-e) < 2*u^2 := by
  rw [← lt_sub_iff_add_lt', div_lt_iff₀ (by linarith : 0 < 1-e)]

end ReciprocalSeam.Precision
