import Std

/-! Four equiprobable assignments of two fair choices on one delivery orbit.
A detector direction may depend on the orbit but pulls back by parity.
The probability assumptions concern the common symmetric error law. -/
namespace Spindle.Interaction
open Lean.Grind

variable {F : Type} [CommRing F]

/-- Every additive response cancels in the signed sum, including
an arbitrary additive prediction subtracted before scoring. -/
theorem cancel (base left right : F) :
    (base+left+right) - (base-left+right) -
    (base+left-right) + (base-left-right) = 0 := by grind

/-- Subtracting the interaction term leaves an additive table. -/
theorem remove (a b c d v : F) (interaction : 4*v = a-b-c+d) :
    (a-v)-(b+v)-(c+v)+(d-v) = 0 := by grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- Pair the assignments arbitrarily. Since the means sum to zero,
at least one pair has nonpositive total mean. For that pair the
success probabilities sum to at most one by symmetry. -/
theorem three_of_four (a b c d : F) (prob : F → F)
    (bound : ∀ x, prob x ≤ 1)
    (symmetry : ∀ x y, x+y ≤ 0 → prob x+prob y ≤ 1)
    (zero : a+b+c+d = 0) :
    prob a+prob b+prob c+prob d ≤ 3 := by
  by_cases h : a+b ≤ 0
  · have := symmetry a b h
    have hc := bound c
    have hd := bound d
    grind
  · have hcd : c+d ≤ 0 := by grind
    have := symmetry c d hcd
    have ha := bound a
    have hb := bound b
    grind

end Spindle.Interaction
