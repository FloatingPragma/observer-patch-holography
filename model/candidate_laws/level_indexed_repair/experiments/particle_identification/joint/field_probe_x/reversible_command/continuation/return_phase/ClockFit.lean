import Lean

namespace MeasuredClockFit

/-- Clear denominators. S is the total weight of one issue and one receipt.
The input inequalities are differences of dated transfer lags on one link. -/
theorem particle (S x width : Int)
    (secondFirst : 2*S - 2*x ≤ width)
    (fourthEighth : -2*S + 10*x ≤ width) :
    4*S ≤ 3*width ∧ (3*width = 4*S → 3*x = S) := by
  omega

theorem motor (S x width : Int)
    (nearVacant : 3*S - 8*x ≤ width)
    (farOccupied : -13*S + 54*x ≤ width) :
    29*S ≤ 31*width ∧ (31*width = 29*S → 31*x = 8*S) := by
  omega

theorem joint (S x width : Int)
    (eleventhFirst : 10*S - 26*x ≤ width)
    (farOccupied : -13*S + 54*x ≤ width) :
    101*S ≤ 40*width ∧ (40*width = 101*S → 80*x = 23*S) := by
  omega

/-- A rate that repeats without drift on both the full Z cycle and the
successive quiet fork marks has vanishing total weight. -/
theorem rate (S x : Int)
    (cycle : 21*x + 3*(S-x) = 9*S) (quiet : 3*x = S-x) :
    S = 0 := by
  omega

end MeasuredClockFit
