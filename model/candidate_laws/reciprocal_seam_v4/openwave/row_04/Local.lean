import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.LocalReports

/-- Use separately for the real and imaginary parts on the three holders. -/
theorem disagreement (a b c : ℝ) :
    (a-b)^2 + (b-c)^2 + (a-c)^2 =
      3*(a^2+b^2+c^2)-(a+b+c)^2 := by ring

/-- The two enrolled contacts see at least one third of total odd weight. -/
theorem path (a b c : ℝ) :
    (a-c)^2 ≤ 2*((a-b)^2+(b-c)^2) := by
  nlinarith [sq_nonneg (a-2*b+c)]

theorem enrolled (p q r : ℝ) (norm : p+q+r=1)
    (bound : r ≤ 2*(p+q)) : 1/3 ≤ p+q := by linarith

end ReciprocalSeam.LocalReports
