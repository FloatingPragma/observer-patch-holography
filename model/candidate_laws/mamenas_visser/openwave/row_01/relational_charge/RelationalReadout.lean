import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

namespace OPH.MamenasVisser.RelationalReadout

/-- Four times the unread sharp-SWAP channel on a sector effect. The endpoint
turns and sector projections leave a sector-word effect fixed. -/
theorem unread_swap [Ring R] (swap f : R) :
    (1 + swap) * f * (1 + swap) + (1 - swap) * f * (1 - swap) =
      2 * (f + swap * f * swap) := by
  noncomm_ring

/-- A comparison transfers the marker to the chosen neighbor with probability
one half. The difference of product-sign means supplies the other factor two. -/
theorem gate_difference (c d : ℝ) :
    (1 + c) / 4 - (1 + d) / 4 = (c - d) / 4 ∧
    (1 - c) / 4 - (1 - d) / 4 = -(c - d) / 4 := by
  constructor <;> ring

end OPH.MamenasVisser.RelationalReadout
