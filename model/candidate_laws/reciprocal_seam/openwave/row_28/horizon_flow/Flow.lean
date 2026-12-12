import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.HorizonFlow

/-- Twice the hyperbolic cosine coefficient from nested radii. -/
theorem nested {u c : ℝ} (hu : 0 < u) (lt : u < 1)
    (weight : 2*u*c=1+u^2) : 1 < c := by
  nlinarith only [weight, sq_pos_of_ne_zero (sub_ne_zero.mpr lt.ne), hu]

/-- The two drops give cosh of one rapidity step. -/
theorem recover {A B c h f g : ℝ}
    (first : f = c*B + (A-c*B)*h)
    (second : g = c*B + (A-c*B)*(2*h^2-1)) :
    A-g = 2*(h+1)*(A-f) ∧ (h-1)*c*B = h*A-f := by
  rw [first, second]
  constructor <;> ring

/-- Direct spherical inversion, including the outer horizon limit. -/
theorem radius {k a b c x y : ℝ}
    (inner : x^2 = 1-k*a^2)
    (outer : y^2 = 1-k*b^2)
    (cross : x*y = 1-c*k*a*b)
    (nonzero : k ≠ 0) :
    (c^2-1)*k*a^2*b^2 = 2*c*a*b - a^2 - b^2 := by
  apply mul_left_cancel₀ nonzero
  have square : (1-c*k*a*b)^2 = (1-k*a^2)*(1-k*b^2) := by
    rw [← inner,← outer,← cross]
    ring
  linear_combination square

/-- The tested two strict matrix inequalities extend to every squared
rate at least 36, including the proposed geometric normalization. -/
theorem gap {A B dd rate : ℝ}
    (short : A < 9/10*B) (long : 0 < 36*(9/10*B-A)+dd)
    (speed : 36 ≤ rate) : rate*(A-B) - dd < -(rate*B)/10 := by
  have h := mul_nonneg (sub_nonneg.mpr speed) (sub_nonneg.mpr short.le)
  linarith only [long, h]

/-- The affine and nested geometric readings must have the opposite sign. -/
theorem incompatible {A B dd rate c : ℝ} (positive : 0 < B)
    (short : A < 9/10*B) (long : 0 < 36*(9/10*B-A)+dd)
    (speed : 36 ≤ rate) (weight : 1 ≤ c)
    (flow : dd = rate*(A-c*B)) : False := by
  have h := gap short long speed
  have hr : 0 < rate := by linarith
  have pos := mul_nonneg (mul_pos hr positive).le (sub_nonneg.mpr weight)
  linarith only [flow, h, pos, mul_pos hr positive]

assert_no_sorry nested
assert_no_sorry recover
assert_no_sorry radius
assert_no_sorry gap
assert_no_sorry incompatible
end ReciprocalSeam.HorizonFlow
