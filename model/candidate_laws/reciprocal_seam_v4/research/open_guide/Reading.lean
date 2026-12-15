import Init

/-!
Scalar identities used by the occupied-guide comparison.
The reduction of observer records to these quantities is in READINGS.md.
-/
namespace ReciprocalSeam.OpenGuide
open Lean.Grind
variable {F : Type} [CommRing F]

/-- A lower entering a tip on B has the opposite bill on A. -/
theorem opposite (f : F) :
    ((-3-f)+3)^2 - (-3-f)^2 + ((f+3)^2-f^2) = 0 := by grind

/-- The extra B flag is active on the empty word. -/
theorem occupied (g d : F) :
    (g-2*g) + (g-d-2*g) = -d-2*g := by grind

/-- An outward write increments the field by three and preserves the local account. -/
theorem reserve (f c : F) :
    (c-f^2) - (c-(f+3)^2) = 6*f+9 := by grind

/-- Squaring one moving block cancels the crossed terms in both components. -/
theorem square (m k a b : F) :
    m*(m*a+k*b)+k*(k*a-m*b) = (m^2+k^2)*a ∧
    k*(m*a+k*b)-m*(k*a-m*b) = (m^2+k^2)*b := by
  constructor <;> grind

/-- Remove the unknown link gain using two frequencies of the local counter. -/
theorem infer (m g a b : F) (ha : (a+m)^2 = m^2+2*g^2)
    (hb : (b+m)^2 = m^2+3*g^2) :
    m*(6*a-4*b) = 2*b^2-3*a^2 := by grind

/-- Reconstruct the tip increment from the contact price and gain. -/
theorem field (m g d : F) (hm : (g-m)*(g+d-m) = g^2) :
    d*(g-m) = m*(2*g-m) := by grind

/-- Each detector includes both the occupied background and the admitted excess. -/
theorem counts (z p x hit miss : F)
    (hh : 2*hit = z*p+x) (hm : 2*miss = z*(1-p)-x) :
    2*(hit+miss) = z := by grind

/-- Opposed output signs remove the common population contributions. -/
theorem returnSignal (p q a b c : F)
    (hp : 4*p = a+b+2*c) (hq : 4*q = a+b-2*c) :
    4*(p-q) = 4*c := by grind

/-- The subtraction retains the two-source term alone. -/
theorem subtraction (background a b joint : F) :
    (background+a+b+joint)-(background+a)-(background+b)+background = joint := by grind

/-- Reflection at the centre makes the parallel two-port minor vanish. -/
theorem reflection (a b : F) : a*(-b)-(-a)*b = 0 := by grind

end ReciprocalSeam.OpenGuide
