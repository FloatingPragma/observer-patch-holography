import Std

/-! The numerical filter certificate and detector hypotheses enter separately. -/
namespace Loom.OpticalBudget
open Lean.Grind

variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- At one corner, each later term spends at most its assigned
nonnegative share times the first response coefficient. -/
theorem corner (first total remaining rate later : K)
    (price : 0 ≤ first) (bound : total ≤ rate * remaining)
    (cost : 5 * later ≤ 12 * total * first) :
    5 * later ≤ 12 * rate * (remaining * first) := by
  have := OrderedRing.mul_nonneg (show 0 ≤ rate * remaining - total by grind) price
  grind

/-- An upper bound on the first reading and a lower bound on
the later one suffice even with correlated scoring errors. -/
theorem comparison (a b hi lo rate : K) (positive : 0 ≤ rate)
    (high : a ≤ hi) (low : lo ≤ b) (signal : 5*b ≤ 12*rate*a) :
    5*lo ≤ 12*rate*hi := by
  have := OrderedRing.mul_nonneg positive (show 0 ≤ hi-a by grind)
  grind

/-- First optical weight m(1-r), later sum at most m*r.
Clear the denominator in the upper bound r/(1-r). -/
theorem conformal (m r later : K) (shrink : r ≤ 1) (tail : later ≤ m*r) :
    (1-r)*later ≤ r*(m*(1-r)) := by
  have := OrderedRing.mul_nonneg (show 0 ≤ 1-r by grind) (show 0 ≤ m*r-later by grind)
  grind

/-- Add one exchanged leg and cancel the offset of its meeting home. -/
theorem join (a b x y z u v : K) (left : u ≤ a+y-x) (right : v ≤ b+z-y) :
    u+v ≤ a+b+z-x := by grind

/-- Clear the positive denominator q(1-q) in the conditional
expectation of one likelihood factor for a projected forecast. -/
theorem forecast (p q r : K) (same : (r-q)*(p-q) ≤ 0) :
    r*p*(1-q)+(1-r)*(1-p)*q ≤ q*(1-q) := by grind

end Loom.OpticalBudget
