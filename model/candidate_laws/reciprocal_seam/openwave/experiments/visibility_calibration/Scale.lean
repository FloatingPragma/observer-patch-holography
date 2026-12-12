import Mathlib.Tactic.NormNum
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Scalar part of the two-wait calibration. The c4 and c5 assumptions, visibility
read and orthogonal resolution are inputs. No action or clock is inferred here
without those inputs. -/

namespace ReciprocalSeam.Visibility

/-- Polarization for either orientation of the second word. -/
theorem contrast (x y w sign : ℝ) (unit : sign^2 = 1) :
    sign * ((x+y+2*sign*w)-x-y) / 2 = w := by
  linear_combination w * unit

/-- X = θ tan(φ/2). Y comes from a second comparison at twice the wait. -/
theorem two_waits (x y t u : ℝ) (first : x = t*u)
    (second : y*(1+u^2) = 4*t*u) :
    y*(t^2+x^2) = 4*x*t^2 := by
  rw [first]
  linear_combination t^2 * second

/-- The response in a positive direction is strictly increasing in t². -/
theorem increasing (x a b : ℝ) (hx : 0 < x) (ha : 0 < a) (hab : a < b) :
    4*x*a/(a+x^2) < 4*x*b/(b+x^2) := by
  have hb := lt_trans ha hab
  have pa : 0 < a+x^2 := add_pos_of_pos_of_nonneg ha (sq_nonneg x)
  have pb : 0 < b+x^2 := add_pos_of_pos_of_nonneg hb (sq_nonneg x)
  rw [div_lt_div_iff₀ pa pb]
  have h : 0 < 4*x^3*(b-a) := by
    exact mul_pos (mul_pos (by norm_num) (pow_pos hx 3)) (sub_pos.mpr hab)
  linarith

/-- A common positive inflation of every loss rescales the inferred action phase. -/
theorem noise (x y t r : ℝ) (law : y*(t^2+x^2) = 4*x*t^2) :
    r*y*((r*t)^2+(r*x)^2) = 4*(r*x)*(r*t)^2 := by
  linear_combination r^3 * law

end ReciprocalSeam.Visibility
