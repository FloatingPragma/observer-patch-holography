import Mathlib.Tactic

namespace ReciprocalSeam.BridgeClock

/-- A detector watches the entrance from the hub to its parent.
The two leaf readings sum to b. The charge that enters is -3 thirds. -/
def work (b : ℚ) := ((b - 3)^2 - b^2)/36

/-- Both alternatives contain exactly the same two single stocks. -/
theorem unchanged_material (neutral lower apparatus b : ℚ) :
    (apparatus + lower + neutral + (b-3)^2/36) -
    (apparatus + neutral + lower + b^2/36) = work b := by
  unfold work
  ring

theorem subtract_background (b : ℚ) : work b + b/6 = 1/4 := by
  unfold work
  ring

theorem sign_reversal : work 2 = -1/12 := by norm_num [work]

theorem three_readings :
    work 0 = 1/4 ∧ work (-3) = 3/4 ∧ work (-6) = 5/4 := by
  norm_num [work]

/-- In the registered field law each face circulation has zero incidence
on a leaf cut and hence on the two-leaf entrance. -/
theorem bridge_fixed (a b entrance : ℚ) (ha : a = 0) (hb : b = 0)
    (hub : entrance - a - b = 0) : entrance = 0 := by
  linarith

def phase (settings : List (ℚ × ℕ)) : ℚ :=
  (settings.map fun p => (p.2:ℚ) * work p.1 / 3).sum

theorem sequence_reading :
    phase [(0,4),(-3,3),(-6,2),(2,4)] = 65/36 := by
  norm_num [phase, work]

/-- No change of the single-stock energies in this expression changes
the comparison, even on a perfect phase meter. -/
theorem zero_freedom (u l u' l' d b : ℚ) :
    (d+l+u+(b-3)^2/36)-(d+u+l+b^2/36) =
    (d+l'+u'+(b-3)^2/36)-(d+u'+l'+b^2/36) := by
  ring

end ReciprocalSeam.BridgeClock
