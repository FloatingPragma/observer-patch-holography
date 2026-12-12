import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three calibrated directions, with common negative pair overlap.
No identification with geodesic directions enters the algebra. -/
namespace ShellNormal

/-- Squared norm of a combination in the equal-overlap frame. -/
def gram (c x y z : ℝ) : ℝ :=
  x^2+y^2+z^2-2*c*(x*y+y*z+z*x)

theorem independent (c x y z : ℝ) (hc : 0 ≤ c) (hd : 2*c < 1)
    (h : gram c x y z = 0) : x = 0 ∧ y = 0 ∧ z = 0 := by
  have e : gram c x y z = (1-2*c)*(x^2+y^2+z^2) +
      c*((x-y)^2+(y-z)^2+(z-x)^2) := by unfold gram; ring
  have h₁ : 0 ≤ c*((x-y)^2+(y-z)^2+(z-x)^2) :=
    mul_nonneg hc (by nlinarith [sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)])
  have h₂ : x^2+y^2+z^2 ≤ 0 := by
    by_contra! hp
    have h₃ := mul_pos (sub_pos.mpr hd) hp
    linarith
  refine ⟨?_,?_,?_⟩ <;> nlinarith [sq_nonneg x,sq_nonneg y,sq_nonneg z]

/-- The three directional comparisons with a unit normal determine
the equation for the lapse. a,b,d are its coefficients in the basis. -/
theorem normal_equation (c a b d x y z : ℝ)
    (hx : x = a-c*(b+d)) (hy : y = b-c*(a+d))
    (hz : z = d-c*(a+b)) (hn : a*x+b*y+d*z = 1) :
    (1-2*c)*(x^2+y^2+z^2)+c*(x+y+z)^2 = (1+c)*(1-2*c) := by
  subst x
  subst y
  subst z
  linear_combination (1+c)*(1-2*c)*hn

/-- In the regular triple case a common squared pitch suffices. -/
theorem pitch (c x : ℝ) (ha : 0 ≤ c)
    (h : (1-2*c)*(x^2+x^2+x^2)+c*(x+x+x)^2 = (1+c)*(1-2*c)) :
    3*x^2 = 1-2*c := by
  apply mul_left_cancel₀ (show 1+c ≠ 0 by linarith)
  linear_combination h

/-- Six 120-degree corners, measured in turns, leave zero spherical area. -/
theorem zero_area (area : ℝ)
    (sphere : 2*area = 6*(1/3 : ℝ)-2) : area = 0 := by linarith

assert_no_sorry independent
assert_no_sorry normal_equation
assert_no_sorry pitch
assert_no_sorry zero_area
end ShellNormal
