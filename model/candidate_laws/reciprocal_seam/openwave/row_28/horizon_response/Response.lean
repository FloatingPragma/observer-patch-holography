import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar implications for a fixed spherical exterior. The physical
clock and entropy identifications are hypotheses of the experiment. -/
namespace ReciprocalSeam.HorizonResponse
set_option autoImplicit false

/-- Unknown common normalization of squared rates cancels. -/
theorem mass {c d m gain f g : ℝ} (gain_ne : gain ≠ 0) (diff : c ≠ d)
    (first : f = gain * (1 - 2*c*m))
    (second : g = gain * (1 - 2*d*m)) :
    m = (g-f) / (2*(c*g-d*f)) := by
  have pos : c*g-d*f ≠ 0 := by
    rw [first, second]
    rw [show c * (gain * (1-2*d*m)) - d * (gain * (1-2*c*m)) = (c-d)*gain by ring]
    exact mul_ne_zero (sub_ne_zero.mpr diff) gain_ne
  apply (eq_div_iff (mul_ne_zero (by norm_num) pos)).mpr
  rw [first, second]
  ring

/-- The outer positive root is unique, strictly above the critical point. -/
theorem unique_outer {x y m : ℝ} (xp : 0 < x) (yp : 0 < y)
    (hx : 1 < 3*x^2) (hy : 1 < 3*y^2)
    (one : x-x^3 = 2*m) (two : y-y^3 = 2*m) : x = y := by
  have factor : (x-y) * (1-x^2-x*y-y^2) = 0 := by linarith
  have cross : 1 < 3*x*y := by
    rcases le_total x y with xy|yx
    · nlinarith only [hx, mul_nonneg xp.le (sub_nonneg.mpr xy)]
    · nlinarith only [hy, mul_nonneg yp.le (sub_nonneg.mpr yx)]
  exact sub_eq_zero.mp ((mul_eq_zero.mp factor).resolve_right
    (by linarith : 1-x^2-x*y-y^2 ≠ 0))

theorem finite_loss {D S y : ℝ} (loss : D = S * (1-y^2)) (drop : y^2 < 1) :
    S = D / (1-y^2) :=
  (eq_div_iff (sub_pos.mpr drop).ne').mpr loss.symm

/-- Slopes at the empty reference. Both squared rate slopes allow a
common drift a, and t is the source slope in units of empty radius. -/
theorem first_response {f g c d a t D S : ℝ}
    (first : f = a-2*c*t) (second : g = a-2*d*t)
    (loss : D = 2*S*t) (response : f ≠ g) :
    S = D * (d-c) / (f-g) := by
  apply (eq_div_iff (sub_ne_zero.mpr response)).mpr
  rw [first, second, loss]
  ring

/-- A paired null prediction with arbitrary background and signal mass. -/
theorem equal_response {c f g m n a : ℝ}
    (static : 0 < 1-2*c*m)
    (first : f * (1-2*c*m) = a * (1-2*c*n))
    (second : g * (1-2*c*m) = a * (1-2*c*n)) :
    f = g :=
  mul_right_cancel₀ static.ne' (first.trans second.symm)

theorem equal_coefficient :
    (3/7:ℝ)*(1-(3/7)^2) = (5/7:ℝ)*(1-(5/7)^2) := by norm_num

theorem discrepancy (b : ℝ) :
    (1-(b/(5/7))^2) - (1-(b/(3/7))^2) = (784/225)*b^2 := by ring

assert_no_sorry mass
assert_no_sorry unique_outer
assert_no_sorry finite_loss
assert_no_sorry first_response
assert_no_sorry equal_response
assert_no_sorry equal_coefficient
assert_no_sorry discrepancy
end ReciprocalSeam.HorizonResponse
