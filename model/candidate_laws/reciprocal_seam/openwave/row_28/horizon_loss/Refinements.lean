import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace HorizonLoss

/-- Bounds per moving label. X is the sum of the second derivative
contributions. Apply the final inequality term by term with that weight. -/
theorem report_cell {a t : ℝ} (ha : 0 ≤ a) (hb : a ≤ 3)
    (ht : 0 ≤ t) (hs : t ≤ 1/500) :
    249/1000 < 1/4 - (a*t)^2 ∧
    2*a^2*t < 3/20 * (1/4 - (a*t)^2) := by
  have p : 0 ≤ a*t := mul_nonneg ha ht
  have q : a*t ≤ 3/500 := by nlinarith
  have z : 249/1000 < 1/4 - (a*t)^2 := by nlinarith
  have w : a^2*t ≤ 9/500 := by
    rw [sq, mul_assoc]
    nlinarith
  exact ⟨z, by linarith⟩

/-- L, B, C are the first three derivatives of the information loss.
This verifies the uniform sign margin for the third divided difference
of the inverse via the mean value theorem in README. -/
theorem report_margin {X L B C : ℝ} (floor : 5 ≤ X) (cap : X ≤ 29)
    (incr : 0 < L) (slope : L ≤ 41/100 + X/500)
    (bend : X-25/6 ≤ B) (jerk : C ≤ 7/2 + 3/20*X) :
    12*L^5 < 3*B^2-C*L := by
  have q : (X-25/6)^2 ≤ B^2 := by nlinarith
  have u : C*L ≤ (7/2 + 3/20*X)*(41/100 + X/500) :=
    mul_le_mul jerk slope incr.le (by linarith)
  have pos : 29/100 < 3*B^2-C*L := by
    nlinarith only [q, u, floor, sq_nonneg (X-5)]
  have lp : L^5 ≤ (47/100 : ℝ)^5 :=
    pow_le_pow_left₀ incr.le (by linarith) 5
  linarith

/-- The coefficients of the third divided difference have absolute
sum at most 4/(3 gap³). Express the bound in units of the odd increment. -/
theorem perturbation {err dd : ℝ} (positive : 2 < dd)
    (bound : -(4/3 * 4000^3 * (2 / 10^11)) ≤ err) : 0 < dd + err := by
  linarith

assert_no_sorry report_cell
assert_no_sorry report_margin
assert_no_sorry perturbation
end HorizonLoss
