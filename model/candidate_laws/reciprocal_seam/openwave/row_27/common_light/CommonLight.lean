import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.CommonLight

/-- One receiver's balanced signed signal distinguishes both a private
three-valued sender mark and a binary material conversion. -/
theorem recover_two_marks {a b c d : ℤ} (ha : -1 ≤ a ∧ a ≤ 1)
    (hb : -1 ≤ b ∧ b ≤ 1)
    (h : a + 3 * c = b + 3 * d) : a = b ∧ c = d := by omega

/-- Travel times on reciprocal stationary segments and vertex delays
shared between orientations give equal sums on the source clock. -/
theorem reciprocal_triangle (ds sf fd delayD delayS delayF gain : ℝ) :
    gain * (ds + delayS + sf + delayF + fd + delayD) =
    gain * (fd + delayF + sf + delayS + ds + delayD) := by ring

/-- The converting source gives an unresolved branch its native half weight.
It retains an orientation contrast without selection at the receiver. -/
theorem unconditioned_triangle :
    ((13:ℝ) + 12)/2 - (13 + 8)/2 = 2 := by norm_num

/-- A common additive offset cancels when the stationary prediction is the
same for both orientations. Reproducing 8 and 12 requires error at least 2
on one reading, in calibrated units of this source clock. -/
theorem triangle_error {common offset error : ℝ}
    (hf : |common + offset - 8| ≤ error) (hr : |common + offset - 12| ≤ error) :
    2 ≤ error := by
  rw [abs_le] at hf hr
  linarith

assert_no_sorry recover_two_marks
assert_no_sorry reciprocal_triangle
assert_no_sorry unconditioned_triangle
assert_no_sorry triangle_error
end OPH.ReciprocalSeam.CommonLight
