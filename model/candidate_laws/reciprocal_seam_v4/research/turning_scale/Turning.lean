import Init

/-!
Scalar parts of the travelling and locality tests. The anticommuting
matrices, detector intervals and norm bounds are checked separately.
-/
namespace ReciprocalSeam.TurningScale
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At three measured pitches one sum of squares predicts the travelling frequency. -/
theorem travel (a b c x y z : F)
    (hx : x^2 = a*(2-a)) (hy : y^2 = b*(2-b)) (hz : z^2 = c*(2-c)) :
    (a+b+c)^2+x^2+y^2+z^2 = 2*(a+b+c+a*b+a*c+b*c) := by
  rw [hx, hy, hz]
  grind

/-- An isolated cap reverses the signed coefficient and leaves the squared price. -/
theorem reverse (m d : F) : (-m)^2+d^2 = m^2+d^2 := by grind

/-- Summing the two opposite reports isolates the two matrix contributions
component by component. -/
theorem opposites (x y : F) : (x+y)^2+(x-y)^2 = 2*x^2+2*y^2 := by grind

/-- The nonnegative square on the right controls a missing comparison. -/
theorem recover (x y : F) : 2*(x+y)^2+2*x^2-y^2 = (2*x+y)^2 := by grind

/-- Each real component contributes a sum of squares to the variance estimate. -/
theorem spread (x y z : F) :
    2*((x-z)^2+(y-z)^2)-(x-y)^2 = (x+y-2*z)^2 := by grind

end ReciprocalSeam.TurningScale
