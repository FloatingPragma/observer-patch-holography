import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ExitBalance

/-- For the two quadrature recoils with the same earlier records,
    summing their signed orbital contributions gives the common collection rate. -/
theorem signed_exit_balance (overlap up down : ℝ)
    (hup : up = (1 - overlap) / 16) (hdown : down = (1 + overlap) / 16) :
    up + down = 1 / 8 := by
  rw [hup, hdown]
  ring

/-- The detector's total quadrature-bin frequency is one eighth. The
    supplied overlap then fixes the collection probability in that bin. -/
theorem fixed_sign_collection (overlap collected total : ℝ)
    (hc : collected = (1 - overlap) / 16) (ht : total = 1 / 8) :
    collected / total = (1 - overlap) / 2 := by
  rw [hc, ht]
  ring

/-- Two daughters at fixed observed signs preserve half their signed
    overlap difference in the conditional collection frequencies. -/
theorem conditional_gap (a b left right : ℝ)
    (hl : left = (1 - a) / 2) (hr : right = (1 - b) / 2) :
    left - right = (b - a) / 2 := by
  rw [hl, hr]
  ring

end OPH.MamenasVisser.ExitBalance
