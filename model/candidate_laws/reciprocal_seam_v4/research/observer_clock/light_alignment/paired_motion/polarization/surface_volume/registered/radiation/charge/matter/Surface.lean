import Init

/-!
Scalar parts of the surface inversion and the finite-box error bounds.
The fermionic and spectral arguments are in BOX.md.
-/

namespace ReciprocalSeam.SignedCurrent
open Lean.Grind
variable {F : Type} [CommRing F]

-- Depth cosine t and sine u are read in the even and odd currents.
theorem surface_node (r c t u : F) (unit : t^2 + u^2 = 1) :
    (r+c*(1-t))^2 + (c*u)^2 = r^2+2*c*(c+r)*(1-t) := by
  grind

-- Match the two horizontal current coefficients to the long wave.
theorem horizontal (x y : F) :
    3*(x-y)^2+(x+y)^2 = 2*(x^2+y^2+(x-y)^2) := by
  grind

-- Cross-multiplied average of the two electric bands.
theorem electric (a b : F) :
    (a+b)+(a-b) = 2*a ∧ (a+b)*(a-b) = a^2-b^2 := by
  grind

-- Convex reciprocal bound after multiplication by the positive denominators.
theorem split (x y s : F) :
    ((2*x-s)+(2*y-s))*(x+y-s) - 2*(2*x-s)*(2*y-s) = 2*(x-y)^2 := by
  grind

-- One direct and one exchanged matrix element.
theorem exchange (x y : F) :
    2*(x^2+y^2)-(x-y)^2 = (x+y)^2 := by
  grind

-- Shifting one charge involves the difference of two energy errors.
theorem loading (a m e f : F) :
    (a+m-f)-(a-e) = m+e-f := by
  grind

end ReciprocalSeam.SignedCurrent
