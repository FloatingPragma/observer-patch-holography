import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Deadline bound on the Relay response at write 33

Use wall periods for time. A unit of responder time takes Z wall
periods. The launch advances a and b are in sender and responder
periods respectively. x is the fourth close at home 11. t is the
return launch. The proposed causal interpretation supplies the
travel lower bound D for each leg and localizes both legs to the
stated stations. This test allows delay in detection. No lower bound
on arrival from the preceding silent sample is used.
-/

namespace UnisonRelay.Belt.Delay

/-- Subtract the responder's wait on the same history. The clocks
can have arbitrary relative offsets. -/
theorem two_legs {a b D Z x t : ℝ}
    (outward : 1 - a + D ≤ x)
    (wait : x + (29 - b)*Z ≤ t)
    (inward : t + D ≤ 36) :
    2*D + (29 - b)*Z ≤ 35 + a := by
  linarith

/-- A trial clock and lower travel time require enough combined
advance. In particular, one wall period and one responder period
have different costs when Z differs from one. -/
theorem required_advance {a b D Z : ℝ}
    (budget : 2*D + (29 - b)*Z ≤ 35 + a) :
    2*D + 29*Z - 35 ≤ a + b*Z := by
  linarith

/-- The bound D ≥ 2.888 is conditional on a front speed, a clock
and a radius calibration. No early arrival is inferred from a bin. -/
theorem no_advance {D Z : ℝ}
    (floorD : 2888/1000 ≤ D)
    (budget : 2*D + (29 - 0)*Z ≤ 35 + 0) :
    Z ≤ 3653/3625 ∧ Z < 1008/1000 := by
  constructor <;> linarith

/-- This includes the limiting case a = b = 1. Earlier availability
than either of those assumptions would need a separate comparison. -/
theorem one_period_each {a b D Z : ℝ}
    (floorD : 2888/1000 ≤ D) (hz : 0 ≤ Z)
    (sender : a ≤ 1) (responder : b ≤ 1)
    (budget : 2*D + (29 - b)*Z ≤ 35 + a) :
    Z ≤ 1889/1750 ∧ Z < 108/100 := by
  have h := mul_le_mul_of_nonneg_right responder hz
  constructor <;> linarith

/-- Equal proper periods at centre and wall, static uniform isotropic
fluid, zero wall pressure. The Schwarzschild interior lapse relation
is an input. Here C is total compactness and y is the regular
positive square root of 1-C. Write u/v for the rate ceiling. -/
theorem uniform_fluid {C y Z u v : ℝ}
    (mass : y^2 = 1-C) (regular : 1 < 3*y)
    (rate : Z*(3*y-1) = 2*y)
    (hu : 0 ≤ u) (bound : v*Z ≤ u) :
    u^2 ≤ (3*u - 2*v)^2 * (1-C) := by
  have upper := mul_le_mul_of_nonneg_right bound
    (show 0 ≤ 3*y-1 by linarith)
  have lower : u ≤ (3*u-2*v)*y := by
    linarith [congrArg (fun a => v*a) rate]
  have square := pow_le_pow_left₀ hu lower 2
  rw [mul_pow,mass] at square
  exact square

theorem uniform_no_advance {C y Z D : ℝ}
    (mass : y^2 = 1-C) (regular : 1 < 3*y)
    (rate : Z*(3*y-1) = 2*y)
    (floorD : 2888/1000 ≤ D)
    (budget : 2*D + (29 - 0)*Z ≤ 35 + 0) :
    C ≤ 412272/13756681 ∧ C < 3/100 := by
  have top := (no_advance floorD budget).1
  have bound : 3625*Z ≤ 3653 := by linarith
  have h := uniform_fluid mass regular rate (by norm_num) bound
  constructor <;> linarith

theorem uniform_one_period_each {C y a b Z D : ℝ}
    (mass : y^2 = 1-C) (regular : 1 < 3*y)
    (rate : Z*(3*y-1) = 2*y)
    (floorD : 2888/1000 ≤ D) (hz : 0 ≤ Z)
    (sender : a ≤ 1) (responder : b ≤ 1)
    (budget : 2*D + (29 - b)*Z ≤ 35 + a) :
    C ≤ 1127568/4695889 ∧ C < 241/1000 := by
  have top := (one_period_each floorD hz sender responder budget).1
  have bound : 1750*Z ≤ 1889 := by linarith
  have h := uniform_fluid mass regular rate (by norm_num) bound
  constructor <;> linarith

assert_no_sorry two_legs
assert_no_sorry required_advance
assert_no_sorry no_advance
assert_no_sorry one_period_each
assert_no_sorry uniform_fluid
assert_no_sorry uniform_no_advance
assert_no_sorry uniform_one_period_each

end UnisonRelay.Belt.Delay
