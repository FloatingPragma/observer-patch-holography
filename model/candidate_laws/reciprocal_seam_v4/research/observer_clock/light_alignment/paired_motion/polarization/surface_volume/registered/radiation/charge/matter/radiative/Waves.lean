import Init

/-! Scalar identities for the two-layer and growing-box arguments. -/

namespace ReciprocalSeam.SignedWaves
open Lean.Grind
variable {F : Type} [CommRing F]

-- Complete the square for the omitted block, with d = floor minus threshold.
theorem tail (d x y : F) :
    d * (d*y^2 + 2*x*y) + x^2 = (d*y+x)^2 := by grind

-- Trace of the Clifford sandwich after multiplication by b, the even component.
-- A real component suffices, then add the imaginary part.
theorem traceLoss (b u v w t x y z : F)
    (norm : u^2+v^2+w^2+b^2 = 1) :
    t^2 - b*(2*t*(u*x+v*y+w*z+b*t)-b*(x^2+y^2+z^2+t^2)) =
      (b*x-u*t)^2+(b*y-v*t)^2+(b*z-w*t)^2 := by
  have h := congrArg (fun r => t^2*r) norm
  grind

-- Changing from a lower support to a bound on the overlap with its vector.
theorem support (lo hi gate pad w : F) :
    gate-pad-(gate-lo)*w-(hi+pad) = gate-hi-2*pad-(gate-lo)*w := by grind

end ReciprocalSeam.SignedWaves
