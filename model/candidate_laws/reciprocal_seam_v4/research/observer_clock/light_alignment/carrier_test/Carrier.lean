import Init

/-!
Scalar part of the two receiver tests. Projector overlaps
and the Cauchy bound on a sum of projected vectors enter
as hypotheses. All probabilities retain the mark weight.
-/

namespace ReciprocalSeam.Guide.Carrier
open Std Lean.Grind

variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
  [IsLinearOrder R] [OrderedRing R]

/-- Add squared projections x,y of a vector of squared norm m.
The real cross term z is bounded by the cosine c of the
smallest angle between their ranges times the two lengths. -/
theorem sumProjection (x y m z c u v : R)
    (norm : 0 ≤ m) (cosine : 0 ≤ c)
    (left : x = u*u) (right : y = v*v)
    (overlap : z ≤ c*(u*v))
    (cauchy : (x+y)^2 ≤ m*(x+y+2*z)) :
    x+y ≤ m*(1+c) := by
  have sq : 0 ≤ (u-v)*(u-v) := by
    by_cases h : 0 ≤ u-v
    · have k := OrderedRing.mul_le_mul_of_nonneg_left h h
      grind
    have k := OrderedRing.mul_le_mul_of_nonneg_left
      (show 0 ≤ v-u by grind) (show 0 ≤ v-u by grind)
    grind
  have ab := OrderedRing.mul_le_mul_of_nonneg_left
    (show 2*(u*v) ≤ x+y by grind) cosine
  have cross := OrderedRing.mul_le_mul_of_nonneg_left
    (show x+y+2*z ≤ (x+y)*(1+c) by grind) norm
  have nonneg := OrderedRing.mul_le_mul_of_nonneg_left cosine norm
  by_cases h : x+y ≤ m*(1+c)
  · exact h
  have pos := OrderedRing.mul_lt_mul_of_pos_left
    (show m*(1+c) < x+y by grind) (show 0 < x+y by grind)
  grind

/-- Two disjoint local answers give c = 1/2 by Bell contraction. -/
theorem home (x y m c : R) (half : 2*c = 1)
    (bound : x+y ≤ m*(1+c)) :
    2*(x+y) ≤ 3*m := by
  have hm : 2*c*m = m := by rw [half]; grind
  grind

/-- For the phase challenge, x is the Bell weight at the cut.
The positive outcome of the dilated charge contrast has
weight y. Compressing the off-diagonal part to the two
Bell ranges gives c² = (1+b)/2. -/
theorem cut (x y m c b d : R) (angle : 2*c*c = 1+b)
    (contrast : 2*y = m+d)
    (bound : x+y ≤ m*(1+c)) :
    2*x-m+d ≤ (2*c)*m ∧ (2*c)^2 = 2+2*b := by grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- A position mark drops the off-diagonal contribution.
The phase changes its sign with every other term fixed. -/
theorem work (fixed g before after : R)
    (old : before = fixed-g) (pulse : after = fixed+g) :
    after-before = 2*(fixed-before) := by grind

end ReciprocalSeam.Guide.Carrier
