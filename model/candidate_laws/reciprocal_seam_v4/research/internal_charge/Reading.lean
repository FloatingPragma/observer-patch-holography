import Init

/-!
Scalar identities for the measured charge comparison.
The passage from booked contacts to the two bands and from the complex
analyser to the signed current is given in the accompanying derivation.
-/
namespace ReciprocalSeam.InternalCharge
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Joint price difference in the units of the integer electric register. -/
theorem end_price (f q s : F) :
    (f+q)^2 - f^2 + (s-1)*q^2 = q*(2*f+s*q) := by
  grind

/-- A single final edge cannot have zero splitting under integer bias. -/
theorem lower_single (f : Int) :
    3 ≤ 9 - 6*f ∨ 9 - 6*f ≤ -3 := by
  omega

/-- Directional sine and scalar return terms leave one minimum on the pitch torus. -/
theorem kinetic (a b c x y z : F)
    (hx : x^2 = 1-a^2) (hy : y^2 = 1-b^2) (hz : z^2 = 1-c^2) :
    (3-a-b-c)^2 + x^2 + y^2 + z^2 =
    2*((1-a)+(1-b)+(1-c)+(1-a)*(1-b)+(1-a)*(1-c)+(1-b)*(1-c)) := by
  rw [hx, hy, hz]
  grind

theorem two_lines (x y d g : F) (one : x^2 = d^2+2*g^2)
    (two : y^2 = d^2+6*g^2) :
    3*x^2-y^2 = 2*d^2 ∧ y^2-x^2 = 4*g^2 := by
  rw [one, two]
  constructor <;> grind

/-- The stores have independent offsets. -/
theorem prices (a b c d : F) :
    (c+d-a)-(c-a) = d ∧ (b-(c-d))-(b-c) = d := by
  constructor <;> grind

/-- Determinant of three samples of a two-frequency signal, with
u and v the weighted amplitudes at the first sample. -/
theorem contrast (u v r s : F) :
    (u*r+v*s)^2-(u+v)*(u*r^2+v*s^2) = -u*v*(r-s)^2 := by
  grind

/-- The two current readings use z = sin²(tW). -/
theorem current (a b d z : F) (ht : a = 2*d*z) (hu : b = 8*d*z*(1-z)) :
    d*(4*a-b) = 2*a^2 := by
  rw [ht, hu]
  grind

theorem intercept (x y r s m k : F) (one : y = m + k*x) (two : s = m + k*r) :
    s-y = k*(r-x) ∧ r*y-x*s = m*(r-x) := by
  rw [one, two]
  constructor <;> grind

theorem exposure (d g x y : F) :
    (d^2+g^2*((2-x)^2+(1+y)^2))-(d^2+g^2*((2-x)^2+(1-y)^2)) =
    4*g^2*y := by
  grind

end ReciprocalSeam.InternalCharge
