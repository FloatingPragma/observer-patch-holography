import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Necessary distance spread for five stations in flat three-space. -/
namespace ReciprocalSeam.ScaleTest
set_option autoImplicit false

/-- Unit positive and negative weights of an affine dependence.
Their squared norms sum to at least 1/2 + 1/3. -/
theorem spread (l u cross within pos neg : ℝ)
    (lower : l^2 ≤ cross) (same : cross = within)
    (upper : within ≤ u^2*(2-pos-neg)/2)
    (support : 5/6 ≤ pos+neg) :
    12*l^2 ≤ 7*u^2 := by
  linarith [mul_le_mul_of_nonneg_left support (sq_nonneg u)]

theorem resolution : (7:ℝ)*(113/100)^2 < 12*(87/100)^2 := by norm_num

/-- A negative second response stays resolved for all nonpositive
corrections from unmeasured faces. -/
theorem signed (base missing : ℝ) (b : base ≤ -(2/1539)) (m : missing ≤ 0) :
    base + missing < -(1/1000) := by linarith

assert_no_sorry spread
assert_no_sorry resolution
assert_no_sorry signed
end ReciprocalSeam.ScaleTest
