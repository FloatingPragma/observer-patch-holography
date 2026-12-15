import Init

/-!
Scalar consequences of the reflection and dispersion hypotheses.
The probabilities, clock calibration and nonzero divisors are checked separately.
-/
namespace ReciprocalSeam.Sheets.Visitor
open Lean.Grind
variable {F : Type} [CommRing F]

theorem normalization (a b : F) (total : a+b = 1) :
    (2*a-1)^2 + 4*a*b = 1 := by grind

/-- Each of the two reflected sums is twice a spectral weight.
The elastic term cancels the diagonal product removed by loading. -/
theorem loaded (B r u v : F) (opposite : u*v = 1) :
    r^2 + (B+r*u)*(B-r*v) = B^2 + r*(u-v)*B := by grind

theorem phase (B r s i z : F) (unit : i^2 = -1) :
    (z*(B^2 + 2*i*r*s*B)-z*B^2)^2 =
    -4*(z*B^2)*z*(r*s)^2 := by grind

/-- Transfer a weight w from the vacant to the occupied sum at price m.
The change of mean is twice m times the combined rest weight 2w. -/
theorem meanFall (a b A B w m : F) (total : a+b = 1) (symm : A+B = 0) :
    4*(a*B-b*A)-4*((a+w)*(B-m*w)-(b-w)*(A+m*w)) = 2*m*(2*w) := by grind

theorem doubled (a b m r : F) (ratio : b*(b+2*m) = r*(a*(a+2*m))) :
    b^2-r*a^2 = 2*m*(r*a-b) := by grind

theorem independent (a b c d : F) :
    (a+b)+(c+d) = (a+c)+(b+d) := by grind

end ReciprocalSeam.Sheets.Visitor
