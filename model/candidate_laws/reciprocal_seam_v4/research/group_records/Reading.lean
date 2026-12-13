import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.GroupRecords

/-- Once both weights have the measured transfer, the nonnegative
    contribution from all other reports cannot restore the original pairs. -/
theorem miss (light heavy first second loss : ℝ)
    (split : light + heavy = 4/9)
    (toMiddle : second = 1/2)
    (toEnd : second * first = 1/4)
    (sum : light*first + heavy*second ≤ loss) : 2/9 ≤ loss := by
  rw [toMiddle] at toEnd sum
  have h : first = 1/2 := by linarith
  rw [h] at sum
  linarith

/-- Two colours and either weak choice give a group charge in thirds. -/
theorem neutral (x y z : ℝ)
    (left : x = (2-4-1)/6)
    (middle : y = (-1+8-1)/6)
    (right : z = (-1-4+2)/6) :
    y/3 = 1/3 ∧ (x+z)/3 = -1/3 := by
  constructor <;> linarith

end ReciprocalSeam.GroupRecords
