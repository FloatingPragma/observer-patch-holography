import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite energy accounting after the spectral estimate for the flower. -/
namespace ReciprocalSeam.Gateway.Budget
set_option autoImplicit false

-- a² and b² represent fresh and predictable powers. z² is the power
-- after they interfere. The triangle inequality allows reabsorption.
theorem interference (a b z : ℝ) (ha : 0 ≤ a) (h : a ≤ b + z) :
    a^2 / 2 - b^2 ≤ z^2 := by
  nlinarith [sq_nonneg (b-z), mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ b+z+a by linarith)]

-- P contains the ticket second moment and the expected booking count.
theorem growth (P fresh predictable spent : ℝ) (hp : 0 ≤ P)
    (h1 : P / 3 - P / 512 ≤ fresh)
    (h2 : predictable ≤ 68 * (P / 512))
    (h3 : fresh / 2 - predictable ≤ spent) :
    P / 32 ≤ spent := by
  linarith

theorem duration (w rate ticks cost capacity : ℝ)
    (hw : 0 < w) (hr : 0 < rate)
    (h : w * rate * ticks ≤ cost) (hc : cost ≤ capacity) :
    ticks ≤ capacity / (w * rate) := by
  apply (le_div_iff₀ (mul_pos hw hr)).mpr
  linarith

assert_no_sorry interference
assert_no_sorry growth
assert_no_sorry duration
end ReciprocalSeam.Gateway.Budget
