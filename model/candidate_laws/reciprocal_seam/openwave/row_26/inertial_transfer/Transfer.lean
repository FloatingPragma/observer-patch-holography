import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar consequences of the exit census, ground equation, response and
four-hop cycle proved in NOTE.md. No assumption of a gravity field here. -/

namespace ReciprocalSeam.InertialTransfer
set_option autoImplicit false

theorem recoil (E q2 K : ℝ) (energy : 34 - 1/7 ≤ E) (upper : E < 34)
    (separated : 196 * q2 ≤ 2 * (1-q2))
    (cycle : 1-q2 ≤ 12 * (51-E) * K)
    (trial : 24*K ≤ 34 + 17*q2 - E) :
    q2 ≤ 1/99 ∧ 1/210 < K ∧ K < 1/76 := by
  refine ⟨by linarith, ?_, by linarith⟩
  by_contra! h
  nlinarith [mul_nonneg (show 0 ≤ 51-E by linarith) (sub_nonneg.mpr h)]

theorem graded (E K a : ℝ) (bind : E < 34)
    (positive : 0 < E+2*a) (mobile : 0 < K) (slow : K < 1/76) :
    0 < K*(E+2*a) ∧ 19*(K*(E+2*a)) < 2*((24+a)/4) := by
  exact ⟨mul_pos mobile positive, by nlinarith [mul_lt_mul_of_pos_right slow positive]⟩

theorem separate_rates (K C J r s b : ℝ)
    (contrast : C ≤ 33) (odd : J ≤ 2) (slow : K < 1/76)
    (h1 : 0 ≤ r) (h2 : 0 ≤ s) (mobile : 0 < K)
    (positive : 0 < 24*r+b)
    (equal : K*(C*r+J*s+2*b) = (24*r+b)/4) :
    423*r + 17*b < 2*s := by
  have w : 0 < C*r+J*s+2*b := pos_of_mul_pos_right (by linarith : 0 < K*(C*r+J*s+2*b)) mobile.le
  linarith [mul_lt_mul_of_pos_right slow w, mul_le_mul_of_nonneg_right contrast h1,
            mul_le_mul_of_nonneg_right odd h2]

assert_no_sorry recoil
assert_no_sorry graded
assert_no_sorry separate_rates
end ReciprocalSeam.InertialTransfer
