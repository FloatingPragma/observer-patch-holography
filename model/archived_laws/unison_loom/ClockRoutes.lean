import Std

/-! Time labels are rational enclosures in any common chart unit.
Each illustrated transmission spans a different pair of local periods.
No simultaneous opening or meeting of the three homes is required. -/

namespace Loom.ClockRoutes

/-- Two positive flight costs and one shared comparison. The unknown
start times cancel. An upper bound on the sum of periods suffices. -/
theorem period_sum (a b c A B C x y : Rat)
    (first : a + x ≤ B) (second : b + y ≤ C) (shared : c ≤ A) :
    x + y ≤ A - a + (B - b) + (C - c) := by
  grind

/-- One-decimal outward rounding. Even 1.6 periods per flight
cannot fit when the three periods have mean at most one. -/
theorem incompatible (a b c A B C : Rat)
    (first : a + 8/5 ≤ B) (second : b + 8/5 ≤ C) (shared : c ≤ A)
    (bound : A - a + (B - b) + (C - c) ≤ 3) : False := by
  have := period_sum a b c A B C (8/5) (8/5) first second shared
  grind

/-- Without a delay a normalized kick and drift have determinant one.
With a delayed term y this determinant increases by y times the restoring
coefficient g. The statement concerns the linear two-component reading. -/
theorem determinant (x y g : Rat) :
    (1 - x*g) * 1 - (x+y) * (-g) = 1 + y*g := by
  grind

end Loom.ClockRoutes
