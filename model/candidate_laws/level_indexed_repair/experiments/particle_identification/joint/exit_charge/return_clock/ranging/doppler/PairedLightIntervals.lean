import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace OPH.PairedLightIntervals

/-- The pilot's first receipt is no later than the earliest possible incoming
ray from the middle's first mark. The raw rates and both origins may differ.
The second actual reply precedes a subsequent strictly later received mark. -/
theorem interval_test {a b u v e f h : ℝ}
    (hu : 0 ≤ u) (hv : 0 < v) (hh : 0 < h) (ha : 0 < a)
    (early : h * e ≤ a) (late : h * f = b)
    (beforeFirstReply : u ≤ e) (afterSecondReply : f < v) :
    u * b < a * v := by
  have eu : h * u ≤ a := le_trans (mul_le_mul_of_nonneg_left beforeFirstReply hh.le) early
  have bf : b < h * v := by rw [← late]; exact mul_lt_mul_of_pos_left afterSecondReply hh
  by_cases zero : u = 0
  · rw [zero, zero_mul]
    positivity
  · have hpos := lt_of_le_of_ne hu (Ne.symm zero)
    calc
      u * b < u * (h * v) := mul_lt_mul_of_pos_left bf hpos
      _ = (h * u) * v := by ring
      _ ≤ a * v := mul_le_mul_of_nonneg_right eu hv.le

/-- Between matched source preparations, an upper bound on changes of the
pilot's full round trip and first leg transfers a measured lower bound on
extra middle dwell to the decrease of the return travel time. -/
theorem source_contrast {di dd fi fd wi wd li ld gap ed ef : ℝ}
    (intact : di = fi + wi + li) (dark : dd = fd + wd + ld)
    (fullError : di - dd ≤ ed) (openingError : fd - fi ≤ ef)
    (dwell : gap ≤ wi - wd) : gap - ed - ef ≤ ld - li := by
  linarith

end OPH.PairedLightIntervals
