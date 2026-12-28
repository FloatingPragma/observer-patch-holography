import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! Two source placements, each timed with two responder service protocols.
The wait is the same at both placements within each protocol. A model gives
each placement its own propagation term and each wait its own correction. -/
namespace OPH.ReturnContrast

/-- The alternating contrast cancels both additive terms. -/
theorem interaction_bound {a b c d x y u v ε : ℝ}
    (ha : |a - (x + u)| ≤ ε) (hb : |b - (x + v)| ≤ ε)
    (hc : |c - (y + u)| ≤ ε) (hd : |d - (y + v)| ≤ ε) :
    a - b - c + d ≤ 4 * ε := by
  linarith only [(abs_le.mp ha).2, (abs_le.mp hb).1,
    (abs_le.mp hc).1, (abs_le.mp hd).2]

/-- Caller 45's four recorded credit spans at rank eight. -/
theorem measured_lower_bound {x y u v ε : ℝ}
    (ha : |4 - (x + u)| ≤ ε) (hb : |1 - (x + v)| ≤ ε)
    (hc : |2 - (y + u)| ≤ ε) (hd : |1 - (y + v)| ≤ ε) :
    (1:ℝ)/2 ≤ ε := by
  linarith only [interaction_bound ha hb hc hd]

end OPH.ReturnContrast
