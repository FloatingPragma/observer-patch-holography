import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ForkEcho

/-- F_j = offset + j * rate on O's pilot scale. Neither parameter is
fixed. Each premise is one observed enclosure of a signed transmission. -/
theorem clock_transfer (empty occupiedEarly occupiedLate offset rate : ℝ)
    (returnAtEmpty : empty < 9 - 9 * rate - offset)
    (firstAtOccupied : occupiedEarly < offset + 2 * rate - 1)
    (secondAtOccupied : occupiedLate < offset + 40 * rate - 39) :
    empty + (31 * occupiedEarly + 7 * occupiedLate) / 38 < 1 := by
  linarith only [returnAtEmpty, firstAtOccupied, secondAtOccupied]

/-- A stationary reciprocal one-way time for this pair of preparations. -/
theorem one_range (d offset rate : ℝ)
    (returnAtEmpty : d < 9 - 9 * rate - offset)
    (firstAtOccupied : d < offset + 2 * rate - 1)
    (secondAtOccupied : d < offset + 40 * rate - 39) :
    d < 1 / 2 := by
  linarith only [clock_transfer d d d offset rate returnAtEmpty firstAtOccupied secondAtOccupied]

assert_no_sorry clock_transfer
assert_no_sorry one_range
end OPH.ForkEcho
