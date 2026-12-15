import Init

/-!
Scalar steps in the active guide reading. The detector timing, block
reduction, counts and branch assumptions are checked separately.
-/
namespace ReciprocalSeam.ActiveRecoil
open Lean.Grind
variable {F : Type} [CommRing F]

/-- A uniform input cancels at the middle site. -/
theorem ends (g u v : F) : g*u - g*v = g*(u-v) := by grind

/-- On one contact mode the opposed and middle block squares to a scalar. -/
theorem block (m k u v : F) :
    m*(m*u + k*v) + k*(k*u - m*v) = (m^2+k^2)*u ∧
    k*(m*u + k*v) - m*(k*u - m*v) = (m^2+k^2)*v := by
  constructor <;> grind

/-- Two motion frequencies give the intercept and the kinetic coefficient. -/
theorem reading (m g a b : F) (one : a^2 = m^2+2*g^2)
    (half : 2*b^2 = 2*m^2+g^2) :
    4*b^2-a^2 = 3*m^2 ∧ 2*(a^2-b^2) = 3*g^2 := by
  constructor <;> grind

/-- The measured squared frequencies predict the third setting directly. -/
theorem reserve (m g a b c : F) (one : a^2 = m^2+2*g^2)
    (half : 2*b^2 = 2*m^2+g^2)
    (third : 25*c^2 = 25*m^2 + 18*g^2) :
    75*c^2 = 11*a^2 + 64*b^2 := by
  calc
    75*c^2 = 3*(25*c^2) := by grind
    _ = 11*(m^2+2*g^2) + 32*(2*m^2+g^2) := by rw [third]; grind
    _ = 11*a^2 + 64*b^2 := by rw [← one, ← half]; grind

/-- A common charge price drops out of a comparison with the same inventory. -/
theorem uniform (k q a b : F) : (a+k*q)-(b+k*q) = a-b := by grind

/-- The two opposite field readings determine the squared exchange contribution. -/
theorem compensation (g a b z d : F) (flip : b = a-d)
    (same : (g-a)*(g+d-a) = (g-z)^2) :
    (g-z)^2 = (g-a)*(g-b) := by
  rw [← same, flip]
  grind

/-- The arithmetic mean cannot give the compensated line at a resolved split. -/
theorem split (g a b z : F) (pair : (g-z)^2 = (g-a)*(g-b)) :
    (2*g-a-b)^2 - 4*(g-z)^2 = (a-b)^2 := by
  rw [pair]
  grind

end ReciprocalSeam.ActiveRecoil
