import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! The two numbers x,y are fractional accelerations, A,B are cubed radii.
A mass in common cancels. The geometry and the field transfer are separate. -/
namespace ReciprocalSeam.DynamicTrace
set_option autoImplicit false

theorem release (A B x y m l inner outer ann : ℝ)
    (i : 3*(A*x+m+inner) = A*l)
    (o : 3*(B*y+m+ann+outer) = B*l) :
    3*(B*y-A*x)+(3*(ann+outer-inner)) = (B-A)*l := by
  linear_combination o-i

theorem bound (A B x y l e err : ℝ)
    (id : 3*(B*y-A*x)+3*err = (B-A)*l)
    (lo : -e ≤ err) (hi : err ≤ e) :
    3*(B*y-A*x)-3*e ≤ (B-A)*l ∧ (B-A)*l ≤ 3*(B*y-A*x)+3*e := by
  constructor <;> linarith

/-- Absolute and blank comparisons with equal vacuum term. -/
theorem difference (A B x y x₀ y₀ l e e₀ : ℝ)
    (h : 3*(B*y-A*x)+3*e = (B-A)*l)
    (j : 3*(B*y₀-A*x₀)+3*e₀ = (B-A)*l) :
    B*(y-y₀)-A*(x-x₀) = e₀-e := by
  linear_combination (h-j)/3

assert_no_sorry release
assert_no_sorry bound
assert_no_sorry difference
end ReciprocalSeam.DynamicTrace
