import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Ports
set_option autoImplicit false

theorem recover (x y : ℝ) (hx : -1 ≤ x) (hy : -1 ≤ y)
    (same : ((1+x)/2)^2 = ((1+y)/2)^2) : x = y := by
  have h : (x-y)*(2+x+y) = 0 := by linarith
  rcases mul_eq_zero.mp h with a|a <;> linarith

theorem angle (d : ℝ) (hd : 5*d^2 = 1) :
    (d-d^2)/(1-d^2) = (5*d-1)/4 := by
  apply (div_eq_iff (by linarith : 1-d^2 ≠ 0)).mpr
  nlinarith [congrArg (fun x : ℝ => x*d) hd]

theorem cover :
    20*(3*((2:ℝ)/5)-1)/4 = 1 ∧
    20*(3*((4:ℝ)/5)-1)/4 = 7 := by
  constructor <;> ring

/-- Provided the degree differs from a double turn by five equal
integer contributions, it cannot be one in either orientation. -/
theorem sectors (m : ℤ) :
    2+5*m ≠ 1 ∧ 2+5*m ≠ -1 ∧ -2+5*m ≠ 1 ∧ -2+5*m ≠ -1 := by omega

theorem freedom (R u : ℝ) (hR : R ≠ 0) (hu : u ≠ 0) :
    (3/(u*R)^2) * (u*R)^2 = (3/R^2)*R^2 := by
  field_simp

assert_no_sorry recover
assert_no_sorry angle
assert_no_sorry cover
assert_no_sorry sectors
assert_no_sorry freedom
end ReciprocalSeam.Ports
