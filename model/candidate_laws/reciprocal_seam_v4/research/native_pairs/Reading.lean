import Init

/-!
Scalar consequences of the ordinary contact, the occupied sign and the sequence test.
The operator reductions and the analytic scope are in CABLE.md and ORDER.md.
-/
namespace ReciprocalSeam.NativePairs
open Lean.Grind
variable {F : Type} [CommRing F]

/-- The second bias makes the same outward transfer release the first difference. -/
theorem reversed (f q : F) :
    (f-q)^2 - f^2 + ((q-f)-q)^2 - (q-f)^2 = 0 := by grind

/-- On the double the electric bill and the additional odd neutral reproduce the trace. -/
theorem both (g d : F) :
    (6*g+d)-4*g = 2*g+d ∧ (2*g-d)-4*g = -(2*g+d) := by
  constructor <;> grind

/-- Characteristic equation of the ordinary charged release above storage. -/
theorem price (x g d : F) :
    (g-x)*(g+d-x)-g^2 = x^2-(2*g+d)*x+g*d := by grind

/-- The two earliest losses at the three-receiver pitch recover the rest cosine. -/
theorem frequency (p a b k c w : F) (h : c = -(2*w))
    (ha : p-a=k) (hb : p-b=4*k*w^2) :
    p-b=(p-a)*c^2 := by rw [h, ha, hb]; grind

/-- The first store quadrature on a sharp line, with the occupied background. -/
theorem phase (x y b p : F) (hu : x^2+y^2=1)
    (hp : 4*p = 4*b+(x+1)^2+y^2) :
    4*(p-b)=2+2*x := by grind

/-- The signed pair correction for a change at each of two visits. -/
theorem change (l r : F) :
    l^2-(l-2*r)^2=4*r*(l-r) := by grind

/-- Cancelling the order-two term requires the integer moment used in the search. -/
theorem moment (l v q : F)
    (h : 3*(l^2*v^2-8*q)=l^2*v^2) :
    2*(l*v)^2=24*q := by grind

/-- The seven-visit cosine coefficients have the right second moment. -/
theorem seven :
    3*(10*3^2+8*1^2-2*5^2: Int) = (3*4: Int)^2 ∧
    5*(10*3^4+8*1^4-2*5^4: Int) - (3^4*4^2: Int) = -3456 := by decide

end ReciprocalSeam.NativePairs
