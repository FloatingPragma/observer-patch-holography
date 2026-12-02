import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.CommonClockUpperPickup

/-- A change of the common oscillator reference preserves the signed
frequency difference. In particular, it cannot make the two lines equal. -/
theorem signed_gap_difference (d reference : ℝ) (resolved : 0 < d) :
    (d - reference) - (-d - reference) = 2*d ∧
      -d - reference < d - reference := by
  constructor <;> linarith

/-- Choosing the lower signed line as the single common vacuum makes
that line the ground read and leaves the other at a positive gap. -/
theorem fixed_vacuum (d : ℝ) (resolved : 0 < d) :
    -d - (-d) = 0 ∧ d - (-d) = 2*d ∧ 0 < d - (-d) := by
  constructor
  · exact sub_self (-d)
  constructor <;> linarith

end OPH.MamenasVisser.CommonClockUpperPickup
