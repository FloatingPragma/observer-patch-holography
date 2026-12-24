import Std

/-! Deterministic implications used by the two receiver comparisons.
Meter error bounds and sampling assumptions enter separately. -/

namespace Spindle.Meters

open Lean.Grind
variable {F : Type} [CommRing F]

/-- Completing the square for a pair of possible loop coefficients.
The constant k is the observed squared norm less its noise allowance. -/
theorem residual (x y b p r a c u v k : F)
    (first : x*a+b*c = p) (second : b*a+y*c = r) :
    x*u^2+2*b*u*v+y*v^2-2*(p*u+r*v)+k =
    x*(u-a)^2+2*b*(u-a)*(v-c)+y*(v-c)^2-(p*a+r*c-k) := by
  grind

/-- The nonnegative square bounds a projection of any displacement
(s,t) within that ellipse. The positive determinant clears the inverse. -/
theorem projection (x y b s t p r : F) :
    (x*s^2+2*b*s*t+y*t^2)*(y*p^2-2*b*p*r+x*r^2) -
    (x*y-b^2)*(p*s+r*t)^2 =
    (x*r*s-y*p*t+b*(r*t-p*s))^2 := by grind

/-- Summing around the three inferred contacts removes any loop field. -/
theorem circulation (a b c u v w i j k : F)
    (ab : i = u-(a-b)) (bc : j = v-(b-c)) (ca : k = w-(c-a)) :
    i+j+k = u+v+w := by grind

/-- The held square loss difference is a centered term minus
a square. It allows a predictor outside the probability interval. -/
theorem advantage (p prediction reading : F) :
    (reading-p)^2-(reading-prediction)^2 =
      2*(reading-p)*(prediction-p)-(prediction-p)^2 := by grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- Orient the observed projection positively. If the measured loop
projects nonnegatively on its mean, a large score forces this sign
on its coefficient, allowing unknown terms and residual noise. -/
theorem signed_term (observed coefficient signal other noise price bound : F)
    (reading : observed = coefficient*signal+other+noise)
    (positive : 0 ≤ signal) (cost : other ≤ price) (error : noise ≤ bound)
    (test : price+bound < observed) : 0 < coefficient := by
  by_cases h : 0 < coefficient
  · exact h
  · have hs : 0 ≤ (-coefficient)*signal := OrderedRing.mul_nonneg (by grind) positive
    grind

/-- Identifying one home fixes a map if its images are pairwise
different. This needs the stated comparison at that home. -/
theorem one_home {A B : Type} (allowed : (A → B) → Prop) (a : A)
    (separate : ∀ f g, allowed f → allowed g → f ≠ g → f a ≠ g a)
    (f g : A → B) (hf : allowed f) (hg : allowed g) (same : f a = g a) : f = g := by
  by_cases h : f = g
  · exact h
  · exact False.elim (separate f g hf hg h same)

end Spindle.Meters
