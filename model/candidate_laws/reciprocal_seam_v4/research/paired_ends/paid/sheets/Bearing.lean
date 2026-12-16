import Init

/-!
Scalar steps in the affine bearing obstruction. The receipt inequalities,
triangle and trigonometric estimates are stated in INERTIAL.md.
-/
namespace ReciprocalSeam.Sheets.Bearing
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Add the endpoint cone slacks for one spatial component. -/
theorem endpoints (t x h v k : F) :
    ((t+k*h)^2-(x+k*v)^2)+((t-k*h)^2-(x-k*v)^2) =
    2*(t^2-x^2)+2*k^2*(h^2-v^2) := by grind

/-- Bearing drift using the two different radial lengths. -/
theorem drift (a b dot : F) :
    a^2+b^2-2*a*b*dot = (a-b)^2+a*b*(2-2*dot) := by grind

/-- Change from the cone test to a bound on a projection. -/
theorem projection (l p z a : F) :
    (l-a)^2-(l^2+p^2-2*l*z) = 2*l*(z-a)-(p^2-a^2) := by grind

/-- Difference between the squared separation and the squared clock offset.
Here c and s are cosine and sine of the common angular bound. -/
theorem angular (p q r t a b c s : F)
    (u : p^2 = r^2+a^2) (v : q^2 = t^2+b^2) :
    p^2+q^2-2*(c*(r*t+a*b)-s*(r*b-a*t))-(a-b)^2 =
    r^2+t^2-2*c*r*t+2*(1-c)*a*b+2*s*(r*b-a*t) := by grind

/-- Separate the angular margin and the ordering of the two radii. -/
theorem slack (r t c : F) :
    r^2-(r^2+t^2-2*c*r*t) = t*(r-t)+(2*c-1)*r*t := by grind

end ReciprocalSeam.Sheets.Bearing
