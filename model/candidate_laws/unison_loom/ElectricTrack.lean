import Std

/-! Charges read relative to a static background and the remaining additive
energy freedom when a source has no independent work record. -/
namespace Loom.ElectricTrack
open Lean.Grind

variable {K : Type} [CommRing K]

/-- Two detector moments identify the two gains when the determinant
does not vanish. This statement concerns the conditional means. -/
theorem separate (a b c d x y z w : K)
    (first : a*x + b*y = a*z + b*w)
    (second : c*x + d*y = c*z + d*w) :
    (a*d-b*c)*(x-z) = 0 ∧ (a*d-b*c)*(y-w) = 0 := by
  constructor <;> grind

/-- A common phase on the complex overlap with a hand projector
preserves the sign probabilities. No coherent paths are combined here. -/
theorem phase (x y c s : K) (unit : c^2 + s^2 = 1) :
    (c*x-s*y)^2 + (s*x+c*y)^2 = x^2 + y^2 := by
  grind

/-- In a balance with source work W, pair count A and price m per
discrepancy, an unobserved payment B can absorb any price shift. -/
theorem shift (W A m B h : K) (balance : W = B + 2*A*m) :
    W = (B - 2*A*h) + 2*A*(m+h) := by
  grind

/-- The equation on a continuing interval is independent of m. -/
theorem no_loss (W m : K) (balance : W = 2*0*m) : W = 0 := by
  grind

/-- A separately measured payment on one loss would determine twice
the price, provided the displayed balance exhausted the exchanges. -/
theorem one_loss (W B m : K) (balance : W = B + 2*1*m) :
    2*m = W-B := by
  grind

end Loom.ElectricTrack
