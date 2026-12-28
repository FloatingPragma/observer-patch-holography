import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace LevelIndexedRepair.DonorBalance

/-- Keep the sign of the donor difference fixed for each release schedule. -/
def contrast (joint0 joint1 serial0 serial1 : ℝ) := (joint0 - joint1) - (serial0 - serial1)

/-- The two chamber readings are fixed across schedules; the two exterior
readings are fixed across the donor swap. Each compartment may be nonlinear. -/
theorem separated (a b j s : ℝ) : contrast (a+j) (b+j) (a+s) (b+s) = 0 := by
  unfold contrast
  ring

/-- The receivers identify the varied source on the partner's exit in joint
release, and its own exit in serial release. The partner has coefficient k. -/
theorem swapped (a b k u v : ℝ) :
    contrast (a*v + k*u) (b*v + k*u) (a*u + k*v) (b*u + k*v) = (a-b)*(v-u) := by
  unfold contrast
  ring

/-- The mixed-impulse bound e and lower velocity separation d have to be
calibrated in the same frame and on the same four exposures. -/
theorem mass_bound {a b u v d e : ℝ} (sep : 0 < d) (lower : d ≤ |v-u|)
    (meter : |(a-b)*(v-u)| ≤ e) : |a-b| ≤ e/d := by
  apply (le_div_iff₀ sep).2
  calc |a-b| * d ≤ |a-b| * |v-u| := mul_le_mul_of_nonneg_left lower (abs_nonneg _)
       _ = |(a-b)*(v-u)| := (abs_mul ..).symm
       _ ≤ e := meter

end LevelIndexedRepair.DonorBalance
