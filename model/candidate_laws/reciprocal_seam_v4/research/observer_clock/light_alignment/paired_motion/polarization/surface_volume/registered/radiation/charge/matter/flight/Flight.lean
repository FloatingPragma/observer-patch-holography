import Init

/-!
Scalar parts of the motion test. The many-body reductions are proved in
the accompanying text and the finite spectra are checked separately.
-/

namespace ReciprocalSeam.LayerMotion
open Lean.Grind
variable {F : Type} [CommRing F]

-- Bound the loss from mixing one added orbital with one vacancy.
theorem blocks (a d b x y : F) :
    d*(a*x^2+(a+d)*y^2-2*b*x*y)-(d*a-b^2)*(x^2+y^2) =
      (d*y-b*x)^2+b^2*y^2 := by grind

-- Difference of two returns, before division by four.
theorem direction (a b r s x y : F) :
    ((a+x*r-y*s)^2+(b+x*s+y*r)^2) -
    ((a+x*r+y*s)^2+(b+x*s-y*r)^2) = 4*y*(b*r-a*s) := by grind

-- Excess work at finite drive.
theorem work (m a : F) : (m+a)^2-m^2=a*(2*m+a) := by grind

-- First correction times the leading price coefficient.
theorem response (m c l a b d : F) :
    -(a+b+d)*c^2 + c*m^2+2*c*m*l+c^2*(b+2*d) =
    c*m*(m+2*l)+c^2*(d-a) := by grind

-- Multiply the sum of the even component and twice the derivative
-- of the depth component by the cubed free energy.
theorem lateral (c r t h : F) :
    let z := h+2*c*(c+r)*(1-t)
    (r+c*(1+t))*z - 2*c^2*(1-t^2)*(r+c) = r*z+c*(1+t)*h := by
  grind

end ReciprocalSeam.LayerMotion
