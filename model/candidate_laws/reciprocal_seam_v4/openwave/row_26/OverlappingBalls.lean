import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The final comparisons after the volume bounds. Geometry and the
identifications of the two measurements are hypotheses of the experiment. -/

namespace ReciprocalSeam.OverlappingBalls

/-- K is sectional curvature in reference-radius units. -/
theorem full {D K : ℝ} (pos : 0 < D) (size : D ≤ 134/1000)
    (jensen : (1-D)^3 ≤ 1-3*(K*(1-D))/5) :
    K ≤ 5*D*(1007/1000) := by
  apply le_of_mul_le_mul_right _ (show 0 < 1-D by linarith)
  have h : D^2 ≤ (21/1000)*(1-D) := by
    nlinarith only [size, mul_nonneg pos.le (sub_nonneg.mpr size)]
  linarith only [jensen,mul_le_mul_of_nonneg_left h pos.le]

theorem weak {d k : ℝ} (pos : 0 < d) (size : d ≤ 154/100000)
    (bound : 5*d*(1-k*(1-d)) ≤ k*(1-d)) :
    5*d ≤ k*(100616/100000) := by
  have hk : 0 ≤ k := by
    by_contra! hn
    have ha := mul_nonpos_of_nonpos_of_nonneg hn.le (show 0 ≤ 1-d by linarith)
    nlinarith only [bound, ha, pos, mul_nonpos_of_nonneg_of_nonpos pos.le ha]
  have h : (1-d)*(1+5*d) ≤ 100616/100000 := by nlinarith [sq_nonneg d]
  linarith only [bound,mul_le_mul_of_nonneg_left h hk]

/-- Eliminates the common gain. The area-deficit ratio uses a > .147. -/
theorem incompatible {D d K k : ℝ}
    (pos : 0 < d) (ratio : 1147*D ≤ 100147*d)
    (strong : K ≤ 5*D*(1007/1000))
    (small : 5*d ≤ k*(100616/100000)) :
    K < (885/1000)*(100*k) := by
  linarith

assert_no_sorry full
assert_no_sorry weak
assert_no_sorry incompatible

end ReciprocalSeam.OverlappingBalls
