import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

namespace MeasuredDisk

/-- Two circles determine both coefficients. -/
theorem coefficients {x y a b g t : ℝ}
    (h : x=g-t*a) (l : y=g-t*b) :
    (b-a)*g=b*x-a*y ∧ (b-a)*t=x-y := by
  rw [h,l]
  constructor <;> ring

/-- Equal conversion of the pulse covariance to squared circumference at
two distinct weights forces the dimensionless curvature amplitude. -/
theorem agreement {x y a b W gain g t : ℝ}
    (different : a ≠ b) (positive : 0<W)
    (h : x=g-t*a) (l : y=g-t*b)
    (c : W*x=gain*(W-a)) (d : W*y=gain*(W-b)) :
    W*t=g ∧ gain=g := by
  have h₁ : W*t=gain := by
    apply mul_right_cancel₀ (sub_ne_zero.mpr different)
    linear_combination -c+d+W*h-W*l
  have h₂ : gain=g := by
    apply mul_right_cancel₀ positive.ne'
    linear_combination -c + W*h - a*h₁
  exact ⟨h₁.trans h₂,h₂⟩

theorem third {g t : ℝ} :
    4*(g-2*t) = 3*(g-t)+(g-5*t) := by ring

theorem error {g t e : ℝ} (s : g-t ≤ 36+e) (m : 50-e ≤ g-2*t)
    (b : g-5*t ≤ 324/5+e) : 17/5 ≤ e := by linarith

assert_no_sorry coefficients
assert_no_sorry agreement
assert_no_sorry third
assert_no_sorry error
end MeasuredDisk
