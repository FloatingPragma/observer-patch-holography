import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.WholeOpening

/-- Convert a measured Gaussian mean to an upper bound on missing weight.
    The compression, cross term and calibration are hypotheses. -/
theorem loss (s b c d t x e : ℝ)
    (mean : s ≤ b * (1-e) + c * e + 2*d*x)
    (young : 2*d*x*t ≤ t^2 * e + d^2)
    (ht : 0 < t) :
    (b-c-t)*t*e ≤ (b-s)*t+d^2 := by
  nlinarith only [young, mul_le_mul_of_nonneg_right mean ht.le]

/-- A lower bound on a signed terminal mean. f is joint target fidelity.
    l bounds the missing weight and q bounds the off-block loss. -/
theorem joint (v t f l q e : ℝ) (hv : 0 ≤ v) (he : e ≤ l)
    (sign : t ≤ v*(2*f-(1-e))+e+q) :
    2*v*(1-f) ≤ (1+v)*l + v - t + q := by
  nlinarith only [sign, he, mul_le_mul_of_nonneg_left he hv]

/-- After agreement by full exchange, the moved number is the translated
    stay number. With both observed means the residual norm vanishes. -/
theorem equality (a b x y u : ℝ)
    (ha : a ≠ 0) (stay : x = b^2) (moved : y = (a+b)^2)
    (shift : y = x + a^2 + 2*a*u) :
    x - 2*b*u + b^2 = 0 := by
  have eq : a*(u-b) = 0 := by nlinarith
  have h := (mul_eq_zero.mp eq).resolve_left ha
  rw [sub_eq_zero.mp h,stay]
  nlinarith

assert_no_sorry loss
assert_no_sorry joint
assert_no_sorry equality
end ReciprocalSeam.OW04.WholeOpening
