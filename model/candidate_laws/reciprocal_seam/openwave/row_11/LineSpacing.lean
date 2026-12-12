import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Work on matched copies. The flag readings on a pulse transfer probability
p from the upper reading to a lower one, without other contributions.
The spacing test is independent of that interpretation of a pulse.
-/

namespace ReciprocalSeam.LineSpacing

theorem mean_change (upper lower p : ℝ) :
    (1 - p) * upper + p * lower - upper = -p * (upper - lower) := by
  ring

theorem descent (upper lower p : ℝ) (order : lower < upper) (transfer : 0 < p) :
    (1 - p) * upper + p * lower < upper := by
  have eq := mean_change upper lower p
  linarith [mul_pos transfer (sub_pos.mpr order)]

/-- An affine unit change keeps the middle line at the midpoint. -/
theorem midpoint (x y z scale offset : ℝ) (step : y - x = z - y) :
    2 * (scale * y + offset) = (scale * x + offset) + (scale * z + offset) := by
  linarith [congrArg (fun a => scale * a) step]

/-- Normalize the first line to one. Even rounding the larger targets
to whole units cannot put the second at the midpoint. -/
theorem no_common_scale (x y z scale offset : ℝ) (step : y - x = z - y)
    (light : scale * x + offset = 1)
    (middle : scale * y + offset ≤ 207 + 1/2)
    (heavy : 3477 - 1/2 ≤ scale * z + offset) : False := by
  linarith [midpoint x y z scale offset step]

end ReciprocalSeam.LineSpacing
