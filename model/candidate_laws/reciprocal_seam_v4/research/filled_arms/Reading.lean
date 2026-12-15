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

/-- In a split the two assignments interfere. Either joint arrival ends the trial. -/
theorem split_balance (p x y : F) :
    ((1-p)*x-p*y)^2 + ((1-p)*y-p*x)^2 + 2*p*(1-p)*(x+y)^2 = x^2 + y^2 := by
  grind

/-- Two moving clock cosines fix the intercept at the alternating pitch. -/
theorem layer_intercept (x y b p : F)
    (one : x = 1-2*b^2-p) (two : 2*y = 2-4*b^2-p) :
    2*y-x = 1-2*b^2 ∧ 2*(y-x) = p := by
  constructor
  · rw [one, two]
    grind
  · grind

/-- Eliminate both signed amplitudes from the quadrature and in-phase counts. -/
theorem weak_arrival (p b c x y z r : F)
    (plus : x = p*(c+b)^2) (minus : y = p*(c-b)^2)
    (bright : z = 2*p*c^2) (dark : r = 2*p*b^2) :
    (x-y)^2 = 4*z*r ∧ x+y = z+r := by
  rw [plus, minus, bright, dark]
  constructor <;> grind

/-- The two-step transfer applied to equal ghost and end values. -/
theorem end_factor (d g x : F) :
    ((-d-x)*((d-x)-g) - g^2) - g*((d-x)-g) = (x+g)^2-(g^2+d^2) := by
  grind

/-- Cayley-Hamilton at determinant one, with a left and right boundary. -/
theorem boundary_step (a b c d u v : F) (unit : a*d-b*c = 1) :
    let x := a*u+b*v
    let y := c*u+d*v
    (a*x+b*y)-(c*x+d*y) = (a+d)*(x-y)-(u-v) := by
  have hu : (a*d-b*c)*u = u := by rw [unit, Semiring.one_mul]
  have hv : (a*d-b*c)*v = v := by rw [unit, Semiring.one_mul]
  grind

/-- Two moving squared half-splittings determine the passive intercept. -/
theorem passive_intercept (x y u v d g : F) (one : u^2 = d^2+x*g^2)
    (two : v^2 = d^2+y*g^2) :
    u^2-v^2 = (x-y)*g^2 ∧ x*v^2-y*u^2 = (x-y)*d^2 := by
  rw [one, two]
  constructor <;> grind

end ReciprocalSeam.FilledArms
