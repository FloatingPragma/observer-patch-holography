import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Matched clock gaps on an expanding chart. Stable proper waits multiply
remaining optical time, fixed comoving light legs subtract a constant. The
geometry and the identification of the two messages are hypotheses. -/
namespace Loom.GapClock

/-- A further wait followed by a flight preserves the affine form. -/
theorem compose (m a b c d : ℝ) :
    c * (a * m - b) - d = (c * a) * m - (c * b + d) := by ring

/-- Normalize the first emission to one. The two emissions are 1 and x.
Arrivals are w-b and wx-b. The flight factor is z, the arrival ratio is y. -/
theorem gaps {w b x y z : ℝ} (hw : 0 < w) (first : w*z = w-b)
    (next : (w-b)*y = w*x-b) : z*(1-y) = 1-x := by
  apply mul_left_cancel₀ hw.ne'
  rw [← mul_assoc, first]
  linarith

/-- A finite second arrival requires a strictly positive remaining budget. -/
theorem reach {x y z : ℝ} (gap : z*(1-y) = 1-x) (hz : 0 < z)
    (hy : 0 < y) : 1-x < z := by
  nlinarith [mul_pos hz hy]

/-- In expansion a positive flight strictly increases the gap. -/
theorem stretches {x y z : ℝ} (gap : z*(1-y) = 1-x) (hz : z < 1)
    (hy : y < 1) : y < x := by
  nlinarith [mul_pos (sub_pos.mpr hz) (sub_pos.mpr hy)]

/-- A bound on the change in gap supplies a bound on the flight factor. -/
theorem tolerance {x y z e : ℝ} (gap : z*(1-y) = 1-x) (hz : 0 < z)
    (small : x*e ≤ y) : 1-x ≤ z*(1-x*e) := by
  rw [← gap]
  exact mul_le_mul_of_nonneg_left (sub_le_sub_left small 1) hz.le

/-- At arrival factors a and ax one may fit the same apparent duration
to a fixed shorter flight b if the waiting time may change. -/
theorem waits {a x b : ℝ} (ha : 0 < a) (ha' : a < 1) (hx : 0 < x)
    (hx' : x < 1) (hb : 0 < b) (budget : b < x*(1-a)) :
    0 < a ∧ a < 1-b ∧ 0 < a*x ∧ a*x < x-b ∧ a*(x-b) < (a*x)*(1-b) := by
  refine ⟨ha, ?_, mul_pos ha hx, ?_, ?_⟩
  · nlinarith [mul_pos (sub_pos.mpr hx') (sub_pos.mpr ha')]
  · linarith
  · nlinarith [mul_pos (mul_pos ha hb) (sub_pos.mpr hx')]

assert_no_sorry compose
assert_no_sorry gaps
assert_no_sorry reach
assert_no_sorry stretches
assert_no_sorry tolerance
assert_no_sorry waits
end Loom.GapClock
