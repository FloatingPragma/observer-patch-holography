import Init

/-!
Scalar implications used by the point readers. The work law,
error bars, spectral support and observer calibration enter separately.
-/
namespace ReciprocalSeam.Sheets.Point
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At first-line energy a the two increments d and e eliminate the fee. -/
theorem threePrices (a d e r m x y z : F)
    (one : a^2 = m^2+x) (two : (a+d)^2 = m^2+y)
    (three : (a+e)^2 = m^2+z) (ratio : z-x = r*(y-x)) :
    2*a*(r*d-e) = e^2-r*d^2 := by grind

/-- Two local parity fractions provide a separate inversion. -/
theorem parity (a c b s u v m : F)
    (one : u*(a-b) = m) (three : v*(c-b) = m) (diff : s = c-a) :
    u*v*s = m*(u-v) := by grind

/-- Remove the isotropic part of a two-axis response. -/
theorem shear (a x y : F) :
    ((a+x^2)-a)*((a+y^2)-a) = (x*y)^2 := by grind

/-- The two mixed normal branches differ in their squared kinetic terms.
Here u and v are sin and cos of the first normal step, x and y those
of the drift due to a single surface harmonic. -/
theorem split (u v x y a b : F) :
    (a+b*(u*y+v*x)^2)-(a+b*(u*y-v*x)^2) = 4*b*u*v*x*y := by grind

/-- Multiplying an entire row by the same fringe amplitude preserves
every linear dependence among the three columns. -/
theorem commonPhase (a b c x y z s : F) (relation : a*x+b*y+c*z = 0) :
    a*(s*x)+b*(s*y)+c*(s*z) = 0 := by grind

/-- The two equal diagonal contributions and two interfering off-diagonal
contributions of the opposite momenta. c is the squared parity fraction. -/
theorem blocked (c phase : F) :
    16-(2+2+2*c*phase+2*c*phase) = 4*(3-c*phase) := by grind

/-- Sum of the same-address and quarter-wave ratios, multiplied by four. -/
theorem quarter (c : F) : (3-c)+(3+c) = 6 := by grind

end ReciprocalSeam.Sheets.Point
