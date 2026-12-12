import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ActionArea

/-- Opposite arms eliminate any fixed linear tilt of the quadratic action. -/
theorem infer {plus minus tilt cost sign write m : ℝ}
    (p : 2*plus = -cost - tilt) (n : 2*minus = -cost + tilt)
    (h : write = -sign*m*cost) :
    write = sign*m*(plus+minus) := by
  have he : plus+minus = -cost := by linarith
  rw [he,h]
  ring

/-- The midpoint triangle is similar to its parent. The positive
quadratic form here is the Gram matrix of two midpoint differences
divided by the area of the parent. -/
theorem determinant (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by ring

/-- Sum of the action for the three paths through one station. -/
theorem triangle {a b d root : ℝ} (ha : 0<a) (hd : 0<d)
    (det : 4*(a*d-b^2)=1) (square : root^2=3) :
    root ≤ 2*(a+d-b) := by
  have pos : 0 < a+d-b := by nlinarith [sq_nonneg (a-d),sq_nonneg (a+d-2*b)]
  have bound : root^2 ≤ (2*(a+d-b))^2 := by
    nlinarith only [det,square,sq_nonneg (a+d-4*b),sq_nonneg (a-d)]
  nlinarith

/-- One weighted term of the area estimate. Summing with t equal
to sum(weight)/sum(area) yields the magnetic lower bound. -/
theorem area_term {weight area t cost : ℝ}
    (ha : 0<area) (eq : area*cost = weight^2) :
    2*t*weight - t^2*area ≤ cost := by
  by_contra! bad
  have h := mul_lt_mul_of_pos_left bad ha
  nlinarith only [h, eq, sq_nonneg (weight-t*area)]

/-- T is the local light distance per comparison and z the shared
positive impedance coefficient. The two action bounds eliminate z. -/
theorem five {T z area root : ℝ}
    (ha : 0<area) (ht : 0<T) (hr : 0<root)
    (electric : 3*root*T*z ≤ 7/27)
    (magnetic : 121*T ≤ 66*z*area) :
    22*(27*root/28)*T^2 ≤ area := by
  have h := mul_le_mul_of_nonneg_left magnetic
    (show 0 ≤ root*T by exact (mul_pos hr ht).le)
  have k := mul_le_mul_of_nonneg_right electric ha.le
  linarith only [h,k]

assert_no_sorry infer
assert_no_sorry determinant
assert_no_sorry triangle
assert_no_sorry area_term
assert_no_sorry five
/-- Use the energy budget of all five paths, but only the area of face zero.
Here a is proper area divided by twice the squared light tick. -/
theorem one_face {a u root : ℝ}
    (ha : 0 < a) (hr : 0 < root)
    (electric : 3*root*u ≤ 7/27)
    (magnetic : 1 ≤ (66/5)*a*u) :
    135*root/154 ≤ a := by
  have h := mul_le_mul_of_nonneg_left electric ha.le
  have k := mul_le_mul_of_nonneg_left magnetic hr.le
  linarith only [h,k]

assert_no_sorry one_face
end ActionArea
