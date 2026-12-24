import Std

/-! Arithmetic for the Spindle clock comparison. The recurrence,
propagation and probability arguments are separate. -/
namespace Spindle.Turns

/-- An integral resonance of the interpolated chart descends to
zero scale if a nonzero slope would place s in the smaller field.
The intercept is the difference from an integer. -/
theorem descend {K : Type} [Lean.Grind.CommRing K] (a b s : K)
    (outside : b ≠ 0 → s*b ≠ -a) (hit : a + s*b = 0) : a = 0 := by
  by_cases h : b = 0
  · grind
  · exact False.elim (outside h (by grind))

/-- The two exceptional phases share one pair of residues. -/
theorem residues :
    (2657 * (-3*245954 + 2*120060) + 494 : Int) % 500000 = 0 ∧
    (2657 * (-2*245954 + 3*120060) + 1296 : Int) % 500000 = 0 := by decide

/-- The error in the relation follows from three individual errors
in turns, after removing arbitrary integer windings. -/
theorem mismatch {K : Type} [Lean.Grind.CommRing K] [LE K] [LT K]
    [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]
    (x y u e : K) (a : -e ≤ x) (b : x ≤ e) (c : -e ≤ y) (d : y ≤ e)
    (h : -e ≤ u) (k : u ≤ e) :
    -513285*e ≤ 500000*u - 2657*(2*y-3*x) ∧
    500000*u - 2657*(2*y-3*x) ≤ 513285*e := by grind

/-- TV margin using pi below 22/7 and the squared occurrence count.
The mismatch bound uses 0.1027 turns as the distance to the nearest integer. -/
theorem margins :
    (22*221*10^6)^2*7147 < (7*588*10^8)^2 ∧
    513285*2*10000 < 1027*10^7 := by decide

/-- One complete extra revolution. The squared gap times 25
is at least 105, so the leakage probability is at most 24/105. -/
theorem gap {K : Type} [Lean.Grind.CommRing K] [LE K] [LT K]
    [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]
    (z : K) (h : 2 ≤ z) : 105 ≤ (5*z-1)^2 + 24 := by
  have aux : 0 ≤ (5*z-10)*(5*z+8) := by
    exact Lean.Grind.OrderedRing.mul_nonneg (by grind) (by grind)
  grind

/-- Probability margins with one percentage point of error per trial. -/
theorem four :
    (800+35)^4 * 1000 < 4 * (35*100)^4 ∧
    987^4 * 100 > 94 * 1000^4 := by decide

end Spindle.Turns
