import Init

/-!
Scalar steps in the comparison with the blank.
The oscillator decomposition and numerical square are separate checks.
-/
namespace ReciprocalSeam.Guide.Blank
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Completing the square for an excited denominator d after subtracting
the proposed threshold. In the application d is strictly positive. -/
theorem square (d y z : F) :
    d*(d*y^2 + 2*z*y) + z^2 = (d*y+z)^2 := by grind

/-- Pair remainder in the arithmetic and harmonic mean comparison. -/
theorem paired (a b : F) :
    a*a + b*b - 2*a*b = (a-b)^2 := by grind

/-- Changing the inventory offset of both settings together is invisible
when buying motion from the held setting. -/
theorem held (move hold u v : F) :
    (move+u+v)-(hold+u+v) = move-hold := by grind

/-- On a blank comparison, an opposite shift on every lower and dual
remains invisible on the entire neutral inventory. -/
theorem neutral (price n u v shift : F) :
    price+n*(u+shift)+n*(v-shift) = price+n*u+n*v := by grind

/-- A common shift of both prices survives a comparison with blank. -/
theorem common (price u v shift : F) :
    price+(u+shift)+(v+shift) = price+u+v+2*shift := by grind

end

/-- Bounds for the mobile contribution after subtracting the base, when
the only unpaid terms are bounded electric error and parked cost.
All inputs are expressed in the same integer units. -/
theorem stripPark (floor upper paid mobile parked residual cap width : Int)
    (low : floor ≤ paid) (high : paid ≤ upper)
    (bill : paid = mobile + parked + residual)
    (p : 0 ≤ parked) (q : parked ≤ cap)
    (r : 0 ≤ residual) (s : residual ≤ width) :
    floor-cap-width ≤ mobile ∧ mobile ≤ upper := by omega

end ReciprocalSeam.Guide.Blank
