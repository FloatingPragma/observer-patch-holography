import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Restored
set_option autoImplicit false

/-- The electric displacement left after one free interval and the inverse
exchange. The initial field cancels by linearity. -/
theorem afterWait (x y z : ℝ) (hx : x = -17) (hy : y = 0) (hz : z = 3) :
    3 * (-(6*x-y-z)/9) = 35 ∧
    9 * ((-(6*x-y-z)/9) - (-(6*y-x-z)/9)) = 119 := by
  constructor <;> linarith

/-- Witnesses on the covering integers. Modulo 197, either translation is
arbitrary, including when the outer writer must also set the parity bit. -/
theorem reach (m bit : ℤ) :
    18 * (11*m) = m + 197*m ∧
    15 * (-105*(m-35*bit))+35*bit = m-197*(8*(m-35*bit)) := by
  constructor <;> ring

/-- The two calibrated readings suffice for every signed mixture contrast.
No access to the hidden draw is required. -/
theorem price (a b c d h g p q r s u v : ℝ)
    (det : a*d-b*c ≠ 0)
    (first : r = a*p + b*q) (second : s = c*p + d*q)
    (left : u*(a*d-b*c) = h*d-g*c) (right : v*(a*d-b*c) = g*a-h*b) :
    u*r + v*s = h*p + g*q := by
  apply mul_right_cancel₀ det
  rw [first,second]
  calc
    _ = (u*(a*d-b*c))*(a*p+b*q)+(v*(a*d-b*c))*(c*p+d*q) := by ring
    _ = _ := by rw [left,right]; ring

/-- Changes cancel in nats if the noise is also the bulk register. -/
theorem balance (alphabet old newNoise oldCap newCap : ℝ)
    (oldLaw : oldCap=alphabet-old) (newLaw : newCap=alphabet-newNoise) :
    (newCap-oldCap)+(newNoise-old)=0 := by linarith

/-- Two negative responses test the leading kernel even with arbitrary
signed second moment and common offset. -/
theorem separation (n d a b r s : ℝ)
    (inner : r*n=a*n^2-b) (outer : s*(n+d)=a*(n+d)^2-b)
    (time : 0<n) (step : 1≤d) (positive : 0<a) (sign : s<0) :
    2*a < s-r := by
  have hd : 0<d := by linarith
  have : 0 < (s-r-2*a)*n := by
    nlinarith [mul_pos positive (sq_pos_of_pos hd),
      mul_nonneg (mul_pos positive time).le (sub_nonneg.mpr step),
      mul_neg_of_neg_of_pos sign hd]
  by_contra! bad
  exact (not_lt.mpr (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr bad) time.le)) this

assert_no_sorry afterWait
assert_no_sorry reach
assert_no_sorry price
assert_no_sorry balance
assert_no_sorry separation
end ReciprocalSeam.Restored
