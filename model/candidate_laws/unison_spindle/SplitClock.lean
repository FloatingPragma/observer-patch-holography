import Std

/-! Algebra for Spindle's three rotations. The measured rank, the
two-frequency theorem and the expectation argument enter separately. -/

namespace Spindle.Split

/-- After applying the two-frequency theorem to the total time, the
three nonnegative angles add up to one twelfth of a turn. In units
of this increment a full turn is 12. The two later phase deficits
vanish only on whole turns. -/
theorem placement {K : Type} [Lean.Grind.CommRing K] [LE K] [LT K]
    [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [Lean.Grind.OrderedRing K]
    (a b c : K) (total : a+b+c = 1) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (turnB : b = 0 ∨ 12 ≤ b) (turnC : c = 0 ∨ 12 ≤ c) :
    a = 1 ∧ b = 0 ∧ c = 0 := by grind

/-- Clear denominators in the mean of the two sign scores.
p is the forecast, q the comparison and z the true plus probability. -/
theorem mean {K : Type} [Lean.Grind.CommRing K] (p q z : K) :
    z*p*(1-q)+(1-z)*(1-p)*q = q*(1-q)+(z-q)*(p-q) := by grind

/-- The extra contribution of a single opening harmonic to the
weighted expected score. Apply to both sine and cosine coordinates. -/
theorem change {K : Type} [Lean.Grind.CommRing K] (u v x y a b : K) :
    u*(x*a-y*b)+v*(y*a+x*b)-(u*x+v*y) =
      (u*x+v*y)*(a-1)+(v*x-u*y)*b := by grind

/-- The first coordinate of the harmonic shift is grounded at the
identity. A full winding gives zero chord. -/
theorem chord {K : Type} [Lean.Grind.CommRing K] (a b : K)
    (unit : a*a+b*b = 1) : (a-1)*(a-1)+b*b = 2*(1-a) := by grind

end Spindle.Split
