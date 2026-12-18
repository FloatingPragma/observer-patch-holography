import Std

/-! Algebra for the Loom hand comparison. The optical chart, route
lengths and Bernoulli analyser are inputs to these implications. -/
namespace Loom.RouteClock
open Lean.Grind

section
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- At each optical instant, v is speed and w the proper fraction.
p is a lower bound on mean speed, with complementary fraction u. -/
theorem tangent (p u v w : K) (hp : p*p+u*u = 1) (hv : v*v+w*w = 1) :
    p*v+u*w ≤ 1 := by
  have a : 0 ≤ (p-v)^2 := OrderedRing.sq_nonneg
  have b : 0 ≤ (u-w)^2 := OrderedRing.sq_nonneg
  grind

/-- Integrating the tangent over an interval of length D bounds its
optical deficit D-W even if the available time is shorter than A. -/
theorem deficit (p u D A V W : K) (hp : p*p+u*u = 1)
    (positive : 0 < u) (speed : 0 ≤ p) (short : D ≤ A) (unit : u ≤ 1)
    (length : A*p ≤ V) (integral : p*V+u*W ≤ D) :
    A*(1-u) ≤ D-W := by
  have a := OrderedRing.mul_nonneg speed (show 0 ≤ V-A*p by grind)
  have b := OrderedRing.mul_nonneg (show 0 ≤ A-D by grind) (show 0 ≤ 1-u by grind)
  have c : A*p*p+A*u*u = A := by grind
  apply Classical.byContradiction
  intro h
  have d := OrderedRing.mul_pos positive (show 0 < A*(1-u)-(D-W) by grind)
  grind

/-- For q the projection of p onto the allowed interval, the test
factor has conditional expectation at most one under any r in it.
Both sides have been multiplied by q (1-q). -/
theorem projection (p q r : K)
    (side : (p ≤ q ∧ q ≤ r) ∨ (r ≤ q ∧ q ≤ p) ∨ p = q) :
    r*p*(1-q)+(1-r)*(1-p)*q ≤ q*(1-q) := by
  rcases side with ⟨a,b⟩ | ⟨a,b⟩ | h
  · have := OrderedRing.mul_nonneg (show 0 ≤ q-p by grind) (show 0 ≤ r-q by grind)
    grind
  · have := OrderedRing.mul_nonneg (show 0 ≤ p-q by grind) (show 0 ≤ q-r by grind)
    grind
  · subst p
    grind

end

/-- A common proper fraction u per leg and a rate w with u*w=theta
give the same phase on any concatenation. -/
theorem common {K : Type} [CommRing K] (u w theta x y t : K) (cal : u*w = theta)
    (advance : y = x+u*t) : w*y = w*x+theta*t := by grind

end Loom.RouteClock
