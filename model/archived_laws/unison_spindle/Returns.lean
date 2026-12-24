import Std

/-! Finite algebra for the charge detector and reunion tests. -/
namespace Spindle.Returns
variable {K : Type} [Lean.Grind.CommRing K]

/-- At fixed block weights the difference of the two block identities
is invisible. It has trace one, so two normalized outputs cannot
differ by any nonzero multiple of it. -/
theorem hidden (a b : K) (balanced : a=b) : a-b=0 := by grind

theorem fixedTrace (c : K) (same : 3*c-2*c=0) : c=0 := by grind

/-- A scalar shift of the plus effect must be nonnegative and
nonpositive on the two orthogonal complements. -/
theorem fixedEffect {A : Type} [LE A] [Std.Antisymm (α := A) (· ≤ ·)]
    (c z : A) (left : z ≤ c) (right : c ≤ z) : c=z :=
  Std.Antisymm.antisymm _ _ right left

/-- Conditional expectation of the bet on the next sign,
after clearing both denominators. -/
theorem bet (p u r : K) :
    r*p*(1-u)+(1-r)*(1-p)*u = u*(1-u)+(r-u)*(p-u) := by grind

/-- Discriminant of the sum of two weighted rank-one effects.
q is their squared overlap. -/
theorem eigen (g f q : K) :
    (g+f)^2-4*g*f*(1-q) = (g+f*(2*q-1))^2+4*f^2*q*(1-q) := by grind

/-- Independent scalar readings with error variances u and 6.
After clearing the denominator, moving away from the combining
weight u/(u+6) increases the variance by a square. -/
theorem combine (u w : K) :
    (u+6)*(u*(1-w)^2+6*w^2)-6*u = ((u+6)*w-u)^2 := by grind

/-- Scalar completing-the-square identity for removing Gaussian noise.
Set b=1-2*a*v and use b*x²+2*a*v*(x+m)²=(x+2*a*v*m)²+2*a*v*b*m². -/
theorem deconvolve (x a v m : K) :
    (1-2*a*v)*x^2+2*a*v*(x+m)^2 =
    (x+2*a*v*m)^2+2*a*v*(1-2*a*v)*m^2 := by grind

/-- The gap in Young's scalar inequality times the positive price. -/
theorem transport (p x y : K) :
    x^2+p^2*y^2-2*p*x*y = (x-p*y)^2 := by grind

/-- The two launch phases cancel when comparing at a return. -/
theorem localComparison (x y common : K) :
    (common+x)-(common+y) = x-y := by grind

/-- Reserve 18 tails of 1/400 and two tails of 4 per million per trip. -/
theorem family : 18 * 2500 + 2 * 407 * 4 < 50000 := by decide

end Spindle.Returns
