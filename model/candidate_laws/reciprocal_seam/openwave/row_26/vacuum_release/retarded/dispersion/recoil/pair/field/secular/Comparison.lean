import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar estimates for the one-tick comparison and finite memory response. -/
namespace ReciprocalSeam.Secular
set_option autoImplicit false

theorem oneStep : (1/6:ℝ) * (16/988) -
    ((1/162+3/800)^2+(21/20)*(3/800))/12 > 23/10000 := by norm_num

theorem finite (x y err : ℝ) (gap : 23/10000 ≤ y)
    (small : err ≤ (8:ℝ)*(42/1000000+(42/1000000)^2))
    (blank : x ≤ err) :
    x < 34/100000 ∧ 19/10000 < y - err := by constructor <;> linarith

theorem kernel (s : ℝ) (h : 0 ≤ s) :
    1 - 3*s ≤ (1+s)^3 ∧
    (1+s)^3 - (1-3*s) ≤ 6*s*(1+s)^3 := by
  have h3 : 0 ≤ s^3 := by nlinarith [mul_nonneg h (sq_nonneg s)]
  constructor <;> nlinarith [sq_nonneg (s^2)]

theorem axisTrace :
    (9*(35/128) - 6*(5/16) + 2*(3/8):ℝ) = 171/128 := by norm_num

theorem memory (u v : ℝ) (p : 0 < u)
    (low : (1-31/10000)*u ≤ v) (high : v ≤ (1+31/10000)*u) :
    (1-63/10000)*u^2 < v^2 ∧ v^2 < (1+63/10000)*u^2 := by
  have hp : 0 < u^2 := by nlinarith
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr low) (show 0 ≤ v+(1-31/10000)*u by linarith)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr high) (show 0 ≤ (1+31/10000)*u+v by linarith)]

assert_no_sorry oneStep
assert_no_sorry finite
assert_no_sorry kernel
assert_no_sorry axisTrace
assert_no_sorry memory
end ReciprocalSeam.Secular
