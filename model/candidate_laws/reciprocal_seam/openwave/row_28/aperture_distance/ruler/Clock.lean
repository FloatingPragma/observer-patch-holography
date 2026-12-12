import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace DiamondClock

/-- The energy of the barycentre against the tip velocity measures
    the Lorentz factor, with common dimensional scale removed. -/
theorem speed {rad mean energy gain : ℝ}
    (nonzero : 0 < rad) (centred : energy = rad * gain)
    (record : energy = rad * mean) : mean = gain :=
  mul_left_cancel₀ nonzero.ne' (record.symm.trans centred)

/-- Eliminate the second leg's sinh using equality of transverse components. -/
theorem turn {a b su cu sv sz cz p q : ℝ}
    (crossing : a * su = b * sv)
    (along : q * sv = cu * sz - p * su * cz) :
    su * (b * p * cz + a * q) = b * cu * sz := by
  linear_combination q * crossing + b * along

/-- The ordered-kernel bound for one coefficient with weighted inclusion
    at most one half. -/
theorem coefficient {term mass gain : ℝ} (lo : 1 ≤ gain)
    (budget : 2 * mass ≤ 1)
    (upper : term ≤ 1 + (gain - 1)*mass) :
    2*term ≤ 1 + gain := by
  nlinarith [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr budget)]

assert_no_sorry speed
assert_no_sorry turn
assert_no_sorry coefficient
end DiamondClock
