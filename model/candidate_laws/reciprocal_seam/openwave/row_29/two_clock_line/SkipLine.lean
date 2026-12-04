import Mathlib.Tactic

namespace ReciprocalSeam.TwoClockLine

/-- The same measured mode can have a different phase per retained interval
without any alteration of the propagation law. These are five consecutive
quadrature samples from one local reader. -/
theorem skipOne {c y0 y1 y2 y3 y4 : ℝ}
    (first : y0 + y2 = 2 * c * y1)
    (centre : y1 + y3 = 2 * c * y2)
    (last : y2 + y4 = 2 * c * y3) :
    y0 + y4 = 2 * (2 * c ^ 2 - 1) * y2 := by
  calc
    y0 + y4 = (2 * c * y1 - y2) + (2 * c * y3 - y2) := by linarith
    _ = 2 * c * (y1 + y3) - 2 * y2 := by ring
    _ = 2 * (2 * c ^ 2 - 1) * y2 := by rw [centre]; ring

/-- This is a sampling control on the recorded line, not a physical
frequency shift. The sampled line must be visible to estimate the ratio. -/
theorem native_skip_marker {y0 y1 y2 y3 y4 : ℝ}
    (first : y0 + y2 = 2 * (2 / 3) * y1)
    (centre : y1 + y3 = 2 * (2 / 3) * y2)
    (last : y2 + y4 = 2 * (2 / 3) * y3)
    (visible : y2 ≠ 0) :
    (y0 + y4) / (2 * y2) = -1 / 9 := by
  rw [skipOne first centre last]
  field_simp [visible]
  ring

end ReciprocalSeam.TwoClockLine
