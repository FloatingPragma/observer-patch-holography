import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ProbeTradeoff

/-- Under the measured equal-split law and common prepared sector weight,
    either sign of the collected mark has the same rate for both daughters. -/
theorem collected_sign_independent (marked left right : ℝ)
    (hleft : left = (1 - marked) / 4)
    (hright : right = (1 - marked) / 4) :
    left = right := by
  rw [hleft, hright]

/-- An orbital-response difference can enter the joint two-mark outcome
    only multiplied by the calibrated fraction left over after collection. -/
theorem joint_difference (marked collected left right u v : ℝ)
    (hcollected : collected = (1 - marked) / 2)
    (hleft : left = marked * u) (hright : right = marked * v) :
    left - right = (1 - 2 * collected) * (u - v) := by
  rw [hleft, hright, hcollected]
  ring

end OPH.MamenasVisser.ProbeTradeoff
