import Mathlib

namespace OPH.MamenasVisser.TwoStepEnergy

/-- The finite energy dial with first and second dressed displacements.
The quadrature `x` reads the cosine of the one-step phase. -/
def dial (nearest second x : ℝ) : ℝ :=
  nearest * (1 - x) + 2 * second * (1 - x ^ 2)

/-- The stationary and quarter-turn settings leave a free coupling. -/
theorem two_common_references :
    dial 1 0 1 = dial (3 / 8) (5 / 16) 1 ∧
      dial 1 0 0 = dial (3 / 8) (5 / 16) 0 := by
  norm_num [dial]

theorem difference (x : ℝ) :
    dial (3 / 8) (5 / 16) x - dial 1 0 x = (5 / 8) * x * (1 - x) := by
  unfold dial
  ring

/-- Two independent moving references determine every held reading
when the preparation has only the first two displacement terms. -/
theorem predicted_from_two_references (nearest second x : ℝ) :
    dial nearest second x =
      dial (dial nearest second (-1) / 2)
        ((dial nearest second 0 - dial nearest second (-1) / 2) / 2) x := by
  unfold dial
  ring

end OPH.MamenasVisser.TwoStepEnergy
