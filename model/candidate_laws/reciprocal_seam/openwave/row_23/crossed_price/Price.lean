import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-! Scalar consequences for the calibrated two-window bridge experiment. -/

namespace ReciprocalSeam.OW23.CrossedPrice

open Real

theorem sharp (x : ℝ) :
    (((x+3)+1)^2 - (x+3)^2 - ((x+1)^2 - x^2))/18 = 1/3 := by ring

/-- The four unmarked complex amplitudes sorted by total occupancy.
The linear term collects the two opposite switches. -/
def power (a b c d e f : ℝ) := (a+c+e)^2+(b+d+f)^2

theorem average (a b c d e f : ℝ) :
    (power a b c d e f + power a b (-d) c (-e) (-f) +
     power a b (-c) (-d) e f + power a b d (-c) (-e) (-f)) / 4 =
    a^2+b^2+c^2+d^2+e^2+f^2 := by unfold power; ring

/-- The final left charge probability includes both private coins.
Multiply by the gap 1/3 and include the low price -1/18. -/
theorem mean_price (x y : ℝ) :
    (-1:ℝ)/18 + (1/3) *
      ((1+(3*cos x-cos y)^2+(3*sin x-sin y)^2+(cos (x+y))^2+(sin (x+y))^2)/32)
    = 5/72 - cos (x-y)/16 := by
  rw [cos_sub]
  linarith [sin_sq_add_cos_sq x, sin_sq_add_cos_sq y, sin_sq_add_cos_sq (x+y)]

/-- Symmetric one-record changes to each earlier visit.
No small-angle limit is used. -/
theorem crossed (a t : ℝ) :
    2*cos a - cos (a + 2*t) - cos (a - 2*t) = 4 * (sin t)^2 * cos a := by
  rw [cos_add,cos_sub,cos_two_mul]
  have h := congrArg (fun z : ℝ => z * cos a) (sin_sq_add_cos_sq t)
  dsimp at h
  linarith

theorem profile_relation (x : ℝ) : cos (2*x) = 2*(cos x)^2 - 1 :=
  cos_two_mul x

end ReciprocalSeam.OW23.CrossedPrice
