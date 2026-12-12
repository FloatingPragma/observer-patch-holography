import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A return and its complement share a voltage calibration. -/
namespace ReciprocalSeam.PulseInterval
set_option autoImplicit false

noncomputable def prob (s q : ℝ) := (1+2*s+q)/4

/-- Use the same fluctuating field on both passes. q is its second
moment of the one-order pass probability. -/
theorem opposite (s q : ℝ) :
    prob s q - prob (1-s) (1-2*s+q) = 3*(2*s-1)/4 := by
  unfold prob
  ring

/-- Two more settings in quadrature give the gain even at zero contrast. -/
theorem all_four {s q t v : ℝ} (circle : q+v=s+t-1/4) :
    prob s q + prob (1-s) (1-2*s+q) + prob t v + prob (1-t) (1-2*t+v)
      = 19/8 := by
  unfold prob
  linarith

theorem decode {s q gain : ℝ} (positive : gain ≠ 0) :
    19/6*(gain*prob s q-gain*prob (1-s) (1-2*s+q))/(gain*(19/8)) = 2*s-1 := by
  apply (div_eq_iff (mul_ne_zero positive (by norm_num))).mpr
  unfold prob
  ring

/-- Delays in units of the sender's free comparisons. -/
theorem excess {near far : ℝ} (nonneg : 0 ≤ near)
    (bound : 6-far ≤ (26/25)*(4-near)) : 46/25 ≤ far-near := by
  linarith

assert_no_sorry opposite
assert_no_sorry all_four
assert_no_sorry decode
assert_no_sorry excess
end ReciprocalSeam.PulseInterval
