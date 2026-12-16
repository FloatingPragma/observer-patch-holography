import Init

/-!
Identities after clearing the denominators. The isolated root, the meter
interpretation and the bounds on the omitted lines are separate hypotheses.
-/
namespace ReciprocalSeam.Sheets.Winding
open Lean.Grind
variable {F : Type} [CommRing F]

/-- The measured first two harmonics determine the ratio of
multiplicity g to period d, before selecting either integer. -/
theorem multiplicity (g d a b t : F)
    (first : 32*d*a = g*t) (second : 64*d*b = g*t^2) :
    1024*d^2*a^2 = 64*d*b*g := by
  have h : (32*d*a)^2 = (g*t)^2 := by rw [first]
  rw [second]
  grind

/-- A measured triple of inverse lengths fixes the squared speed
and offset, then the squared price. Here v denotes speed squared. -/
theorem calibration (x f s v n z p : F)
    (neg : v*n = x^2-(-s-f)^2) (zero : v*z = x^2-f^2)
    (pos : v*p = x^2-(s-f)^2) :
    v*(2*z-n-p) = 2*s^2 ∧ v*(p-n) = 4*s*f ∧ x^2 = v*z+f^2 := by
  constructor
  · grind
  constructor <;> grind

/-- The unused half-offset reading is fixed before sampling. -/
theorem reserve (x f s v n z p r : F)
    (neg : v*n = x^2-(-2*s-f)^2) (zero : v*z = x^2-f^2)
    (pos : v*p = x^2-(2*s-f)^2) (held : v*r = x^2-(s-f)^2) :
    v*(8*r+n-6*z-3*p) = 0 := by grind

/-- For a fixed seat, a and b are the available and blocked shares
and u and v their respective unconditioned work contributions.
This writes the disturbance without any assumption of equal shares. -/
theorem neutral (a b u v : F) (total : a+b=1) :
    2*(b*u+a*v) = u+v-(a-b)*(u-v) := by
  have h : b = 1-a := by grind
  rw [h]
  grind

end ReciprocalSeam.Sheets.Winding
