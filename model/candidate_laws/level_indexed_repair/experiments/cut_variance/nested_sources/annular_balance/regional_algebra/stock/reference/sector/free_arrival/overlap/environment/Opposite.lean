import Std

/-! Opposite changes in the two bands, with independent positive scales. -/
open Lean.Grind
namespace OPH.IndependentPayment

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.LawfulOrderLT R]
    [Std.IsLinearOrder R] [OrderedRing R]

/-- a, b and c absorb the positive factors radius / entropy conversion.
p and q include the positive squared-radius widths of the surveyed bands. -/
theorem opposite_changes (a b c p q x y z inner outer : R)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hp : 0 < p) (hq : 0 < q)
    (hx : 0 ≤ x) (hy : y < 0) (hz : 0 ≤ z)
    (first : p * inner = b * y - a * x)
    (second : q * outer = c * z - b * y) :
    inner < 0 ∧ 0 < outer := by
  have h₁ := OrderedRing.mul_nonneg (show 0 ≤ a by grind) hx
  have h₂ := OrderedRing.mul_pos hb (show 0 < -y by grind)
  have h₃ := OrderedRing.mul_nonneg (show 0 ≤ c by grind) hz
  constructor
  · by_cases h : inner < 0
    · exact h
    have := OrderedRing.mul_nonneg (show 0 ≤ p by grind) (show 0 ≤ inner by grind)
    grind
  · by_cases h : 0 < outer
    · exact h
    have := OrderedRing.mul_nonneg (show 0 ≤ q by grind) (show 0 ≤ -outer by grind)
    grind

#print axioms opposite_changes
end OPH.IndependentPayment
