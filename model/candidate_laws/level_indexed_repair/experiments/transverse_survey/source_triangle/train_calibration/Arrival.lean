import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.SourceTriangle

/-- Two labelled issuances at 43 and their receipts at 66, with a unit-width
emission and reception window at either date and a fixed delay plus offset. -/
theorem stationary_lane {x y a b u v h k s off : ℝ}
    (hs : 0 ≤ s) (hu : u ≤ 1) (hv : 0 ≤ v) (hh : 0 ≤ h) (hk : k ≤ 1)
    (first : x + u + off = s * (a + h))
    (last : y + v + off = s * (b + k)) :
    y - x - 1 ≤ s * (b - a + 1) := by
  have w := mul_nonneg hs (show 0 ≤ 1 - k + h by linarith)
  nlinarith only [hu, hv, first, last, w]

/-- A conservative bound that allows ties in the local receipt order. -/
theorem held_composition_gap {q s : ℝ}
    (horder : (11:ℝ)/13 ≤ q) (hdates : (11:ℝ)/13 ≤ s) :
    (18:ℝ)/13 ≤ 2*q + 2*s - 2 := by linarith

end OPH.SourceTriangle
