import Std

/-! Algebra of a fair allocation in one circuit. The rotation,
independent detectors and coin law are premises of the application. -/
namespace Spindle.Allocation
open Lean.Grind

variable {F : Type} [CommRing F]

/-- Rotate a complex amplitude x + i y by either sign of an angle.
The real and signed imaginary contrasts agree after multiplication
by the tangent. The premises clear the cosine denominator. -/
theorem signed_turn (x y c s tangent : F) (ratio : c*tangent=s) :
    (y*c+x*s) - (y*c-x*s) =
    tangent*((x*c-y*s)+(x*c+y*s)) := by
  rw [← ratio]
  grind

/-- Drop the driven edge. Each remaining term sees a common loop
contribution and a background unchanged by the sign. -/
theorem remote (m plus minus bypass u v : F)
    (first : m*u = 2*plus+bypass) (second : m*v = 2*minus+bypass) :
    m*(u-v)=2*(plus-minus) := by grind

/-- A common slope for the conditional means makes the residual
opposite for the two choices before adding symmetric errors. -/
theorem opposite_errors (x y p q b : F) (mean : x+y=b*(p+q)) :
    x-b*p = -(y-b*q) := by grind

/-- Log of the single exponential process, with denominators cleared. -/
theorem quadratic (x p b r : F) :
    2*r*(x-b*p)-r^2*(x-b*p)^2 =
    (2*r*x-r^2*x^2)+(2*r^2*x*p-2*r*p)*b-r^2*p^2*b^2 := by grind

end Spindle.Allocation
