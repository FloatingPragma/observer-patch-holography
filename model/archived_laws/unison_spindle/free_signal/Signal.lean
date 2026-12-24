import Mathlib.Util.AssertNoSorry
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

/-! Two later comparison signs are independent fair bits on the isolated
contact sequence. The last output belongs to the exterior receiver. -/

namespace Spindle.FreeSignal

def answer (n c d i j : ℕ) : ℕ :=
  ((n + c + i) / 2 + d + j) / 2

theorem combine (n c d i j : ℕ) :
    answer n c d i j = (n + c + 2 * d + i + 2 * j) / 4 := by
  unfold answer
  omega

/-- The sum over the four possible fair signs is four times the mean. -/
theorem rounded_sum (n c d : ℕ) :
    answer n c d 0 0 + answer n c d 1 0 +
    answer n c d 0 1 + answer n c d 1 1 = n + c + 2*d := by
  simp only [combine]
  omega

/-- Doubling the count of the second outside input removes its background.
The sign of q is supplied by the entering loads. -/
theorem response (q x ca cb da db : ℝ) (unit : q^2 = 1) :
    q * ((1 + q*x + ca + 2*da)/4 - (1 + q*(1-x) + cb + 2*db)/4 -
      (ca - cb + 2*(da-db))/4) = (2*x-1)/4 := by
  calc
    _ = q^2 * ((2*x-1)/4) := by ring
    _ = _ := by rw [unit, one_mul]

theorem after_disclosure :
    (3/4 : ℝ) / (3/4 + 3/8) = 2/3 ∧
    (1/2 : ℝ) / (1/2 + 1/8) = 4/5 := by
  constructor <;> norm_num

assert_no_sorry combine
assert_no_sorry rounded_sum
assert_no_sorry response
assert_no_sorry after_disclosure
#print axioms combine
#print axioms rounded_sum
#print axioms response
#print axioms after_disclosure
end Spindle.FreeSignal
