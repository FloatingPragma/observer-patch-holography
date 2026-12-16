import Init

/-!
Scalar identities behind the link comparison. The interference
instrument and the finite propagation law are separate hypotheses.
-/
namespace ReciprocalSeam.Sheets.Order
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At each matrix entry the alternating product of two motions
in the span of u and v is a multiple of the same commutator.
Here p, q, r, s denote entries of uu, uv, vu, vv. -/
theorem plane (p q r s a b c d : F) :
    (a*c*p+a*d*q+b*c*r+b*d*s) - (c*a*p+c*b*q+d*a*r+d*b*s) =
    (a*d-b*c)*(q-r) := by grind

/-- Two such multiples commute entry by entry in the summed product. -/
theorem orders (a b x y : F) : (a*x)*(b*y) = (b*x)*(a*y) := by grind

/-- Squared tap amplitudes remove a branch-independent background.
The real and imaginary parts are a,b in the first arm, c,d in the second. -/
theorem difference (a b c d background : F) :
    ((a+c)^2+(b+d)^2+background)-((a-c)^2+(b-d)^2+background)
      = 4*(a*c+b*d) := by grind

/-- The measured squared single-plane intensities at twice the
hold are related by a fourth power of the energy cosine. -/
theorem hold (x y c : F) (twice : y = 2*c*x) :
    y^4 = 16*c^4*x^4 := by rw [twice]; grind

/-- The two opposite electrical references eliminate the self price. -/
theorem signedCut (q : F) :
    ((1+q)^2-1)-((-1+q)^2-1) = 4*q := by grind

end ReciprocalSeam.Sheets.Order
