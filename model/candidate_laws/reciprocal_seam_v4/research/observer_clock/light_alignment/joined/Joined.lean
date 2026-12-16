import Init

/-!
Scalar steps in the threshold, position and detector comparisons.
The field operators and the measured input hypotheses are given separately.
-/
namespace ReciprocalSeam.Guide.Joined
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Difference of the two one-quantum inverse factors after clearing
denominators. The recovered coefficient is nonnegative for a positive hop. -/
theorem inverseDifference (x d a b : F)
    (left : x*a = 1) (right : (x+d)*b = 1) :
    x*(x+d)*(a-b) = d := by
  calc
    _ = (x+d)*(x*a)-x*((x+d)*b) := by grind
    _ = d := by rw [left, right]; grind

/-- Remainder in the two-term inequality for the weighted displacement. -/
theorem weighted (x y a b : F) :
    (x^2 + y^2)*(a^2+b^2) - (a*x+b*y)^2 = (a*y-b*x)^2 := by grind

/-- The angular mean of an interchange followed by inverse rotations
on the two different inputs. Compare the resulting difference frequency
with that of a single rotation. -/
theorem echo (t : F) :
    (1-t)*(2-(1-t)) = 1-t^2 := by grind

/-- Weighted second moments eliminate any two unknown oscillating
quadratures. The weights include the reference stop at phase zero. -/
theorem threeStops (mean x y a b c u v s t : F)
    (unit : a+b+c = 1) (real : a+b*u+c*s = 0) (imag : b*v+c*t = 0) :
    a*(mean+x)+b*(mean+u*x+v*y)+c*(mean+s*x+t*y) = mean := by
  calc
    _ = (a+b+c)*mean+(a+b*u+c*s)*x+(b*v+c*t)*y := by grind
    _ = mean := by rw [unit, real, imag]; grind

end

/-- In a common discrete work unit the raised floor bounds the expected
payment on the selected sites for every input in the accepted band. -/
theorem raisedSites (base accepted surcharge raised : Int)
    (old : base ≤ accepted) (changed : raised ≤ base+surcharge) :
    raised-accepted ≤ surcharge := by omega

end ReciprocalSeam.Guide.Joined
