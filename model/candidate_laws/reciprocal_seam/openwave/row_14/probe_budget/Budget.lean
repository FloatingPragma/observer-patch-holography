import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ProbeBudget

/-- The field remains balanced when the owner adds z times its charge.
A lower stock is charged minus one, so positivity bounds z. -/
theorem shift_cap (w z : ℝ) (local_nonnegative : 0 ≤ w - z)
    (bound : w ≤ 8370425 / 100000000) :
    z ≤ 8370425 / 100000000 := by linarith

/-- One common fraction of the vacant-site ledger. Both extreme
apertures have the same net charge difference. -/
theorem between (inner outer z f : ℝ) (hf : 0 ≤ f) (hg : f ≤ 1)
    (hi : 8380786 / 100000000 ≤ inner)
    (ho : 9012907 / 100000000 ≤ outer)
    (hz : z ≤ 8370425 / 100000000) :
    10360 / 100000000 < (1-f)*inner + f*outer - z := by
  nlinarith [mul_le_mul_of_nonneg_left hi (sub_nonneg.mpr hg),
    mul_le_mul_of_nonneg_left ho hf]

/-- On this restricted inventory, charging the neutral upper and
crediting the negative lower preserves the total but changes the
assigned difference by twice the price. -/
theorem stock_shift (w p n : ℝ) :
    6 * 0 + 2*w + 2*(-w) = 0 ∧
    (n + w + 2*(-w)) - (p + 2*w + (-w)) = n-p-2*w := by
  constructor <;> linarith

/-- Such an assignment vanishes if the same account is required to
leave the prices of every balanced calibration unchanged. -/
theorem balanced (upper lower colour : ℝ)
    (one : upper = 0) (four : lower + 3*colour = 0) :
    upper = 0 ∧ lower = -(3*colour) := by
  exact ⟨one, by linarith⟩

assert_no_sorry shift_cap
assert_no_sorry between
assert_no_sorry stock_shift
assert_no_sorry balanced
end ReciprocalSeam.ProbeBudget
