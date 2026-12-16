import Init

/-!
Scalar checks for the finite charge comparison. The field hypothesis,
functional calculus, voltage trials and statistical bounds are in
the package derivations.
-/
namespace ReciprocalSeam.Guide.SurveyClock
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Difference between the squared radii about a fixed return distribution.
Here a and b are the two self terms, u and v the terms against the return. -/
theorem radius (a b c u v z : F) :
    (a-2*u+z) - (b-2*v+z) = 2*((a-c)-(u-v))-(a+b-2*c) := by grind

/-- The weighted sum of radial differences at a star.
A common radius would require a return share of one minus half the dipole sum. -/
theorem share (action dipoles p : F)
    (balance : action = 2*(1-p)-dipoles)
    (flat : action = 0) : 2*p = 2-dipoles := by grind

/-- Substitution in the two-terminal Dirichlet trial, after clearing the
common determinant. x,y are the two weighted degrees and w the mutual weight. -/
theorem short (x y w : F) :
    let a := y-w
    let b := w-x
    (x*a-w*b, y*b-w*a) = (x*y-w*w, -(x*y-w*w)) := by
  dsimp
  apply Prod.ext <;> simp only <;> grind

/-- Two ordered incidence angles give one return step. -/
theorem reflection (s c : F) (unit : s*s+c*c = 1) :
    c*c-s*s = 1-2*s*s := by grind

/-- Resolvent subtraction in the scalar functional calculus. -/
theorem voltage (t a b : F) :
    a*(1-t*b) - b*(1-t*a) = a-b := by grind

/-- Resolvent difference without a commutation assumption. -/
theorem drive {R : Type} [Ring R] (a b r s : R) (left : r*a = 1) (right : b*s = 1) :
    r*(b-a)*s = r-s := by
  have expand : r*(b-a)*s = r*b*s - r*a*s := by grind
  rw [expand, Semiring.mul_assoc r b, right, left,
      Semiring.one_mul, Semiring.mul_one]

end

/-- A positive integer excess over two cannot be removed by any nonnegative
fixed return charge. Units are the common trial denominator. -/
theorem noFlat (energy scale returnShare : Nat)
    (excess : 2*scale < energy) : energy + 2*returnShare ≠ 2*scale := by omega

end ReciprocalSeam.Guide.SurveyClock
