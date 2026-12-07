import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.Consensus.AffineStations

/-- Two stationary owners with independent affine chart times. Each
direction may even have its own constant prompt travel threshold.
The two credited and two uncredited records exclude this interpretation. -/
theorem four_comparisons_incompatible
    (a b originA originB flightAB flightBA : ℝ) (positiveA : 0 < a)
    (fromB1 : flightBA ≤ (originA + 3*a) - (originB + b))
    (fromB2 : (originA + 5*a) - (originB + 2*b) < flightBA)
    (fromA0 : flightAB ≤ (originB + 2*b) - originA)
    (fromA4 : (originB + 5*b) - (originA + 4*a) < flightAB) : False := by
  linarith

end OPH.Consensus.AffineStations
