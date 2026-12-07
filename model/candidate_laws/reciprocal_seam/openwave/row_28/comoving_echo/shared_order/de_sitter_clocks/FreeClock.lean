import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.Observers.ComovingClocks

/-- The central radar measurement fixes twice the comoving arm in exponential
time. Two outbound null flights across this arm fix the beacon spacing. -/
theorem beacon_spacing (echo launch arm first second : ℝ)
    (radar : 2 * arm = 1 - echo) (one : first = 1 - arm)
    (two : second = launch - arm) (positive : 0 < first) :
    second / first = (2 * launch + echo - 1) / (1 + echo) := by
  have hden : 1 + echo ≠ 0 := by linarith
  apply (div_eq_div_iff (ne_of_gt positive) hden).2
  have hfirst : 1 + echo = 2 * first := by linarith
  have hsecond : 2 * launch + echo - 1 = 2 * second := by linarith
  rw [hfirst, hsecond]
  ring

end OPH.Observers.ComovingClocks
