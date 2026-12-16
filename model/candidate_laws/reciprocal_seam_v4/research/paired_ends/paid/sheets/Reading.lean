import Init

/-!
Scalar implications of the two-sheet measurements on an exact branch.
The work interpretation, line isolation and spin projector are hypotheses
of the comparison. The count reader encloses deviations from this branch.
-/

namespace ReciprocalSeam.Sheets
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At fixed fee, subtracting two work levels eliminates that fee.
Calibrated squared momenta identify the first moving energy after
division by twice the nonzero work difference. -/
theorem calibrated (x f a b u v : F)
    (first : a^2 = x^2 + u) (second : b^2 = x^2 + v) :
    let d := (b+f)-(a+f)
    2*d*a = v-u-d^2 ∧ (2*d)^2*x^2 = (v-u-d^2)^2-(2*d)^2*u := by
  dsimp
  have h : 2*((b+f)-(a+f))*a = v-u-((b+f)-(a+f))^2 := by grind
  refine ⟨h, ?_⟩
  rw [← h]
  grind

/-- Measured spin components are signed velocity fractions.
Their squared norm removes all three unknown kinetic terms. -/
theorem projection (x e a b c u v w : F)
    (energy : e^2 = x^2 + a^2 + b^2 + c^2)
    (hu : e*u = a) (hv : e*v = b) (hw : e*w = c) :
    e^2*(1-u^2-v^2-w^2) = x^2 := by
  rw [← hu, ← hv, ← hw] at energy
  grind

/-- Once a and b are the two measured moving to rest ratios,
no speed or shift is needed to predict the debit at rest. -/
theorem independent (x f a b u v : F)
    (first : u = a*x+f) (second : v = b*x+f) :
    (b-a)*x = v-u ∧ (b-a)*(x+f) = (b-1)*u-(a-1)*v := by
  rw [first, second]
  constructor <;> grind

/-- The neutral disturbance is independent of the fee.
Here p and h are the subnormalized particle and hole costs without it. -/
theorem neutral (a b p h f : F) :
    b*(p+a*f)+a*(h-b*f) = b*p+a*h := by grind

end ReciprocalSeam.Sheets
