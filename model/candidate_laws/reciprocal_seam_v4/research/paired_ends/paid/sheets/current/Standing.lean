import Init

/-!
Scalar implications on the admitted opposite-pitch doublet.
The projector calculation, detector calibration and stationarity are
hypotheses. The receiver checks the integer choices at finite precision.
-/
namespace ReciprocalSeam.Sheets.Standing
open Lean.Grind
variable {F : Type} [CommRing F]

/-- If the tap scale g equals the number of seats times the period,
the local length determines its square. No division at zero. -/
theorem normalization (g e m x z d a b : F)
    (energy : e^2 = m^2 + x^2 + z^2)
    (density : e*g*d = m) (tangent : e*g*a = x) (normal : e*g*b = z) :
    e^2 * (g^2 * (d^2 + a^2 + b^2) - 1) = 0 := by
  rw [← density, ← tangent, ← normal] at energy
  grind

/-- After calibration of the tangential term, the first two
taps identify the internal price. The third gives the normal term. -/
theorem ratios (c m x z d a b : F)
    (density : c*d = m) (tangent : c*a = x) (normal : c*b = z) :
    x*d = m*a ∧ x*b = z*a := by
  rw [← density, ← tangent, ← normal]
  constructor <;> grind

/-- A common return factor recovered from the density test predicts
both of the remote current readings, after clearing denominators. -/
theorem prediction (d a b u v w r : F)
    (density : u = r*d) (first : v = r*a) (second : w = r*b) :
    d*v = u*a ∧ d*w = u*b := by
  rw [density, first, second]
  constructor <;> grind

end ReciprocalSeam.Sheets.Standing
