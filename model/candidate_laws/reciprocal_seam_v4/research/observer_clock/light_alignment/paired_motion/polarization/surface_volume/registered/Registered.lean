import Init

/-!
Scalar steps in the registered charge comparison.
The sign-frame and continuum arguments are in the package.
-/
namespace ReciprocalSeam.Registered
open Lean.Grind
variable {F : Type} [CommRing F]

-- A digit representative has the selected difference on the two sheets.
theorem address (l h a d : F) :
    (d+l) - (1+a^2)*l - a*h = d - a*h - a^2*l := by grind

-- Three faces share their corner counts.
theorem carries (a b c ab ac bc abc : F) :
    (a-ab-ac+abc)+(b-ab-bc+abc)+(ab-abc)+(c-ac-bc+abc)+
    (ac-abc)+(bc-abc)+abc = a+b+c-ab-ac-bc+abc := by grind

-- Components of the limiting rest term and their common norm.
theorem split (x b m k : F) (bulk : b*(1+k^2) = m) (mix : x = k*b) :
    b^2+x^2 = b*m := by
  rw [mix]
  calc
    _ = b*(b*(1+k^2)) := by grind
    _ = _ := by rw [bulk]

-- At a paid anchor the measured scalar is m beta, and the two
-- terminal amplitudes are the components of E beta u / m.
theorem anchor (a b m e x y : F) (left : m*x = -e*a)
    (right : m*y = e*b) :
    m^2*(y^2-x^2) = e^2*(b^2-a^2) := by
  calc
    _ = (m*y)^2-(m*x)^2 := by grind
    _ = _ := by rw [left, right]; grind

-- Difference of the two opposite store choices, including the offset.
theorem price (p charge source g contrast : F)
    (balance : (charge-source)*p + g*contrast = 0) :
    charge*p = source*p-g*contrast := by grind

theorem signs (up down m offset : F)
    (add : up = m+offset) (hole : down = m-offset) :
    up+down = 2*m ∧ up-down = 2*offset := by grind

end ReciprocalSeam.Registered
