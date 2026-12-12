import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Unit-independent inversion under the common two-cut first law. -/
namespace OrdinaryArea

/-- U includes the common 2η. B is the squared radius ratio and z = k a². -/
theorem eliminate {x y U a b qa qb B z : ℝ}
    (an : a ≠ 0) (ratio : b^2 = B*a^2)
    (inside : a*x = qa*U) (outside : b*y = qb*U)
    (ca : qa^2 = 1-z) (cb : qb^2 = 1-B*z) :
    B*(1-z)*y^2 = (1-B*z)*x^2 := by
  apply mul_left_cancel₀ (pow_ne_zero 2 an)
  calc
    a^2 * (B*(1-z)*y^2) = qa^2*(b*y)^2 := by rw [mul_pow, ratio, ca]; ring
    _ = qb^2*(a*x)^2 := by rw [inside, outside]; ring
    _ = a^2*((1-B*z)*x^2) := by rw [mul_pow, cb]; ring

theorem recover {x y B z : ℝ} (den : B*(x^2-y^2) ≠ 0)
    (law : B*(1-z)*y^2 = (1-B*z)*x^2) :
    z = (x^2-B*y^2)/(B*(x^2-y^2)) := by
  rw [eq_div_iff den]
  nlinarith only [law]

theorem sign {x y B z : ℝ} (positive : 0 ≤ z) (den : 0 < B*(x^2-y^2))
    (law : B*(1-z)*y^2 = (1-B*z)*x^2) : B*y^2 ≤ x^2 := by
  nlinarith only [law, mul_nonneg positive den.le]

/-- The fractional volume reading u breaks the unknown area scale. -/
theorem pixel {x N P q u : ℝ} (den : N*q*u ≠ 0)
    (balance : 6*x = N*P*q*u) : P = 6*x/(N*q*u) := by
  rw [eq_div_iff den, balance]
  ring

assert_no_sorry eliminate
assert_no_sorry recover
assert_no_sorry sign
assert_no_sorry pixel
end OrdinaryArea
