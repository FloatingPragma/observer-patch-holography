import Std

/-! The orientation of the annihilator of P K Q for symmetric K. -/
namespace Spindle.Reciprocity
open Lean.Grind

variable {F : Type} [CommRing F]

def det (x y z w : F) := x*w-y*z

/-- Pair the adjugate transform of the alternating form with P K Q.
The result vanishes without requiring K to be diagonal. -/
theorem annihilate (a b c d e f g h x y z : F) :
    (c*h-d*f)*((a*x+b*y)*e+(a*y+b*z)*g)
  + (d*e-c*g)*((a*x+b*y)*f+(a*y+b*z)*h)
  + (b*f-a*h)*((c*x+d*y)*e+(c*y+d*z)*g)
  + (a*g-b*e)*((c*x+d*y)*f+(c*y+d*z)*h) = 0 := by grind

theorem orientation (a b c d e f g h : F) :
    det (c*h-d*f) (d*e-c*g) (b*f-a*h) (a*g-b*e) =
    det a b c d * det e f g h := by
  unfold det
  grind

/-- At the first report the determinant multiplies that orientation
by the determinant of the symmetric opening covariance. -/
theorem first (a b c d e f g h x y z : F) :
    det ((a*x+b*y)*e+(a*y+b*z)*g) ((a*x+b*y)*f+(a*y+b*z)*h)
        ((c*x+d*y)*e+(c*y+d*z)*g) ((c*x+d*y)*f+(c*y+d*z)*h) =
    det a b c d * det e f g h * (x*z-y^2) := by
  unfold det
  grind

end Spindle.Reciprocity
