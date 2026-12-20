import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A fixed real score on the four delivered sign words. The table assumes
mean A = 0, mean B = m, mean AB = c. The probabilities, contrasts and
work targets are hypotheses supplied by the experiment and its calibration.
-/
namespace UnisonKnot.Connected

noncomputable def mean (a b c d m r : ℝ) : ℝ :=
  ((1+m+r)*a + (1-m-r)*b + (1+m-r)*c + (1-m+r)*d)/4

noncomputable def gamma (a b c d : ℝ) : ℝ := (a-b-c+d)/4

theorem difference (a b c d m r s : ℝ) :
    mean a b c d m r - mean a b c d m s = (r-s)*gamma a b c d := by
  unfold mean gamma
  ring

theorem additive (x y u v : ℝ) :
    gamma (x+u) (x+v) (y+u) (y+v) = 0 := by
  unfold gamma
  ring

/-- Each of the two charged means misses its target by at most e.
The detector settings have a separate but common target. -/
theorem bound (a b c d m C g W D e : ℝ) (hc : 0 ≤ C) (hg : 0 ≤ g)
    (pos : |mean a b c d m (-C) - (W + 1/6)| ≤ e)
    (neg : |mean a b c d m C - (W - 1/6)| ≤ e)
    (same : |mean a b c d 0 1 - D| ≤ e)
    (other : |mean a b c d 0 (1-g) - D| ≤ e) :
    g/6 ≤ e*(g + 2*C) := by
  have source : 1/6 + gamma a b c d * C ≤ e := by
    linarith [difference a b c d m (-C) C, (abs_le.mp pos).1, (abs_le.mp neg).2]
  have detector : -(gamma a b c d * g) ≤ 2*e := by
    linarith [difference a b c d 0 1 (1-g), (abs_le.mp same).1, (abs_le.mp other).2]
  linarith [mul_le_mul_of_nonneg_right source hg, mul_le_mul_of_nonneg_right detector hc]

assert_no_sorry difference
assert_no_sorry additive
assert_no_sorry bound

end UnisonKnot.Connected
