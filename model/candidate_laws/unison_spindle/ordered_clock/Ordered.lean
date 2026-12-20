import Std

/-! Ordered readings on two nested trips. The numerical estimates and
the statistical coverage argument are separate. -/

namespace Spindle.Ordered
open Lean.Grind

variable {F : Type} [CommRing F] [LE F] [LT F] [Std.IsLinearOrder F]
  [Std.LawfulOrderLT F] [OrderedRing F]

/-- Extending a chain by a complete observation. Coordinates may
agree on intervening comparisons. A clock speed cap is a premise. -/
theorem append (a b c d rate first last : F)
    (speed : 0 ≤ rate) (gap : b ≤ c)
    (prev : first ≤ rate*(b-a)) (hand : last ≤ rate*(d-c)) :
    first+last ≤ rate*(d-a) := by
  have move : rate*b ≤ rate*c := OrderedRing.mul_le_mul_of_nonneg_left gap speed
  grind

/-- Concatenated complete chains fit between the outer markers.
Apply this once to the two outward legs and once to both trips. -/
theorem nested (wide early inside late first last middle : F)
    (left : first ≤ early) (right : last ≤ late)
    (join₁ : early+inside ≤ middle) (join₂ : middle+late ≤ wide) :
    first+last ≤ wide-inside := by grind

/-- A common additive description with bounded speed also satisfies
the inequality. Only the two separations require speed limits. -/
theorem clock (a b c d rate first last : F)
    (send : first ≤ rate*(b-a)) (receive : last ≤ rate*(d-c)) :
    first+last ≤ rate*((d-a)-(c-b)) := by grind

/-- Reusing the same delay for both nested paths is incompatible with
even one strictly resolved endpoint separation. -/
theorem same_delay (a b c d rate first last : F)
    (send : first ≤ rate*(b-a)) (receive : last ≤ rate*(d-c))
    (seen : 0 < first+last) (same : d-a = c-b) : False := by
  have h := clock a b c d rate first last send receive
  rw [same] at h
  grind

/-- The gap between the return legs alone is a difference of two
intervals. Lower bounds on both do not give its sign. -/
theorem back {R : Type} [CommRing R] (a b c d : R) :
    (d-b)-(c-a) = (d-c)-(b-a) := by grind

/-- Any supporting slope gives a bound on total angular change when
the joint likelihood lies in the confidence set. -/
theorem likelihood (observed threshold offset cost slope : F)
    (included : threshold ≤ observed)
    (tangent : observed - slope*cost ≤ offset) :
    threshold-offset ≤ slope*cost := by grind

/-- A sole complete hand straddles the pivot. No scalar time labels
can have all three differences equal to the complete-chain scores. -/
theorem split (x pivot y whole : F) (seen : 0 < whole)
    (first : pivot-x = 0) (last : y-pivot = 0) (both : y-x = whole) :
    False := by grind

/-- Every allocation of the measured lower bound to the two
subintervals works for the one whole-hand inequality. -/
theorem allocation (x whole part : F) (start : 0 ≤ part) (finish : part ≤ whole) :
    x ≤ x+part ∧ x+part ≤ x+whole ∧ (x+whole)-x = whole := by grind

/-- The detector covector kills every linear combination of the
triplet after transport and the fixed axis, including rotations
of any angle about that axis in the calibrated generator. -/
theorem dark {R : Type} [CommRing R] (a b c x y z u v : R) :
    (b*z-c*y)*(u*x+v*a) + (c*x-a*z)*(u*y+v*b) + (a*y-b*x)*(u*z+v*c) = 0 := by
  grind

end Spindle.Ordered
