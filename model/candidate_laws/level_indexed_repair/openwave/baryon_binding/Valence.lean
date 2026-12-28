import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace OPH.ValenceReadings

private theorem nonzero_square {x : ℤ} (h : x ≠ 0) : 1 ≤ x^2 := by
  rcases lt_or_gt_of_ne h with hneg | hpos
  · have : x ≤ -1 := by omega
    nlinarith [mul_nonneg (show 0 ≤ -x-1 by omega) (show 0 ≤ -x+1 by omega)]
  · have : 1 ≤ x := by omega
    nlinarith [mul_nonneg (show 0 ≤ x-1 by omega) (show 0 ≤ x+1 by omega)]

/-- A wrong pair of sharp net-flavour counts must cost at least one unit
in the two separately observable squared residuals (3ΔQ)² and (ΔT)². -/
theorem wrong_pair (u d : ℤ) (wrong : u ≠ 0 ∨ d ≠ 0) :
    1 ≤ (2*u-d)^2 + (u-d)^2 := by
  by_cases he : 2*u-d = 0
  · have ht : u-d ≠ 0 := by omega
    nlinarith [nonzero_square ht, sq_nonneg (2*u-d)]
  · nlinarith [nonzero_square he, sq_nonneg (u-d)]

/-- If both measured generators already have integer differences, one
unit in either reading suffices without the factor nine. -/
theorem integer_current_pair (q t : ℤ) (wrong : q ≠ 0 ∨ t ≠ 0) :
    1 ≤ q^2 + t^2 := by
  rcases wrong with h | h
  · nlinarith [nonzero_square h, sq_nonneg t]
  · nlinarith [nonzero_square h, sq_nonneg q]

end OPH.ValenceReadings
