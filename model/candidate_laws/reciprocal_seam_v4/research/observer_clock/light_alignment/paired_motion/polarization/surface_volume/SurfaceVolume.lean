import Init

/-!
Scalar steps in the surface and charge comparisons.
The operator domains, spectral convergence and count bounds are in the text.
-/
namespace ReciprocalSeam.SurfaceVolume
open Lean.Grind
variable {F : Type} [CommRing F]

-- Each squared depth is (r-l)^2 / 4. Compare the sums of two reports.
theorem pairing (a b c d : F) :
    (c-a)^2 + (d-b)^2 - ((d-a)^2 + (c-b)^2) = 2*(a-b)*(d-c) := by grind

-- Eight times the trial metric at (h,l,r).
def ruler (t h l r : F) : F :=
  (t+5)*h*h + 4*(l*l + r*r + h*(l+r))

-- Multiplication by the route moment removes both mixed terms.
theorem inverse (t h l r : F) :
    let x := (t+5)*h + 2*l + 2*r
    let y := 2*h + 4*l
    let z := 2*h + 4*r
    8*x - 4*y - 4*z = 8*(t+3)*h ∧
    -4*x + (8+2*t)*y + 2*z = 8*(t+3)*l ∧
    -4*x + 2*y + (8+2*t)*z = 8*(t+3)*r := by
  dsimp
  grind

theorem axial (t : F) : ruler t 2 (-1) (-1) = 4*(t+3) := by
  unfold ruler
  grind

-- Real and imaginary entries of Q = r I - i sigma.v.
theorem spinor (r x y z : F) :
    r*(-y) + z*x + y*r - x*z = 0 ∧
    -r*x - z*y + y*z + x*r = 0 ∧
    r*r + z*z + y*y + x*x = r*r + x*x + y*y + z*z := by grind

theorem difference (m e f s t : F)
    (a : e^2 = m^2+s) (b : f^2 = m^2+t) :
    (e-f)*(e+f) = s-t := by grind

-- The two unequal crossing phases in a reflected interval.
-- c = cos(q D), s = sin(q D), and b is the jump divided by q.
theorem trace (c s b : F) (unit : c*c+s*s = 1) :
    (c*(c-b*s)-s*s) + (b*(c*s+s*(c-b*s)) - s*s + (c-b*s)*c)
      = 2 - (4+b*b)*s*s := by grind

-- The two half-intervals have opposite boundary derivatives.
-- At either end the Robin condition reduces to this factor.
theorem boundary (p q c s : F) :
    (-q*q*s+p*q*c) - p*(q*c+p*s) = -(q*q+p*p)*s := by grind

end ReciprocalSeam.SurfaceVolume
