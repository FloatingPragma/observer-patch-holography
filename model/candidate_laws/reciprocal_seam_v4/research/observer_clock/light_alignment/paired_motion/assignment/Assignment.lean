import Init

/-!
Identities for the paired assignment tests. The geometrical action on
the directions, memory preparation and electric controls are inputs.
-/
namespace ReciprocalSeam.Guide.Assignment
open Lean.Grind

section
variable {F : Type} [CommRing F]

def change (a b : F) (z : F × F) := (a*z.2, b*z.1)
def mix (p q r s : F) (z : F × F) := (p*z.1+q*z.2, r*z.1+s*z.2)

/-- A quarter turn interchanging two sharp rays twice commutes with
every linear half turn, including those with arbitrary scalar phases. -/
theorem sharp (a b p q r s : F) (z : F × F) :
    change a b (change a b (mix p q r s z)) =
    mix p q r s (change a b (change a b z)) := by
  apply Prod.ext <;> simp only [change, mix] <;> grind

/-- Two balanced exchanges square to a sharp transfer up to scalar.
The other setting reverses its relative phase. -/
theorem controlled (t r i : F) (cancel : t*t+r*r = 0) (z : F × F) :
    let quarter := mix t r r t
    let other := change (-i) i
    quarter (quarter (other z)) =
      (-(other (quarter (quarter z))).1, -(other (quarter (quarter z))).2) := by
  apply Prod.ext <;> simp only [change, mix] <;> grind

/-- Miss probability m bounds the squared normalized trace a.
On 0 ≤ a ≤ m ≤ 1/2 the right side is nonnegative. -/
theorem tracking (a m : F) :
    4*m*(1-m)-4*a*(1-a) = 4*(m-a)*(1-m-a) := by grind

/-- Unnormalized bright and dark ports share the diagonal terms. -/
theorem contrast (x y u v : F) :
    ((x+u)^2+(y+v)^2) - ((x-u)^2+(y-v)^2) = 4*(x*u+y*v) := by grind

/-- Four relative amplitudes with the common factor 1/4 removed.
The two inputs have unit norms. -/
theorem counts (c s d t : F) (first : c^2+s^2 = 1) (second : d^2+t^2 = 1) :
    2*((c-d)^2+(s-t)^2) + 2*((c+d)^2+(s+t)^2) + 4+4 = 16 := by grind

/-- Full cost of the field in excess of twice the mean return. -/
theorem commonField (u v m : F) :
    (u+v-2*m)^2 = (u-m)^2 + (v-m)^2 + 2*(u-m)*(v-m) := by grind

end

/-- The order on the two-charge history differs by commuting two
paths with exactly one endpoint in common. -/
theorem loop {M : Type} [Ring M] (a b c d : M) (touch : a*b = -(b*a)) :
    a*(b*(c*d)) = -(b*(a*(c*d))) := by
  rw [← Semiring.mul_assoc, touch, Ring.neg_mul, Semiring.mul_assoc]

end ReciprocalSeam.Guide.Assignment
