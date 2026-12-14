import Init

/-!
Scalar consequences of the recorded transfers. The finite clock branch,
track encoding, visibility and spectral identification are separate inputs.
-/
namespace ReciprocalSeam.FilledArms
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Pricing a new slot changes the sum independently of the moving rank. -/
theorem one_more (n k f : F) :
    ((n-(k+1))*f^2 + (k+1)*(f+3)^2) - ((n-k)*f^2 + k*(f+3)^2)
      = 6*f + 9 := by
  grind

/-- Two measured pitches eliminate the hopping contribution. -/
theorem intercept (x y m g : F) (one : x^2 = m^2+g^2)
    (two : y^2 = m^2+3*g^2) :
    3*x^2-y^2 = 2*m^2 ∧ y^2-x^2 = 2*g^2 := by
  rw [one, two]
  constructor <;> grind

/-- The extra and missing charge readers use increments relative to rest. -/
theorem recoil (x y m g : F)
    (one : (m+x)^2 = m^2+g^2)
    (two : (m+y)^2 = m^2+3*g^2) :
    y^2-3*x^2 = 2*m*(3*x-y) := by
  grind

/-- A common phase of the two measured overlaps cancels. -/
theorem against_reference (x y c s : F) (unit : c^2+s^2 = 1) :
    (c*x-s*y)*c+(s*x+c*y)*s = x ∧
    (s*x+c*y)*c-(c*x-s*y)*s = y := by
  have hx : (c^2+s^2)*x = x := by rw [unit, Semiring.one_mul]
  have hy : (c^2+s^2)*y = y := by rw [unit, Semiring.one_mul]
  constructor <;> grind

/-- The matched promotion costs the same on both mobile inputs. -/
theorem fixed_transfer (a b w m : F) :
    (a+m-(a+w)) + (b+w-(b-m)) = 2*m := by
  grind

end ReciprocalSeam.FilledArms
