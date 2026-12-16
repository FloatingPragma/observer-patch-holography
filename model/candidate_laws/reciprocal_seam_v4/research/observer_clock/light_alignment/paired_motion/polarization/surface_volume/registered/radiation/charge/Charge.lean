import Init

/-!
Scalar identities for the two shears, field work and the vertical moment
calculation. Geometry, positive spectra and ground-energy estimates are
proved in the adjoining derivations.
-/

namespace ReciprocalSeam.LayerCharge
open Lean.Grind
variable {F : Type} [CommRing F]

-- s is the duration of a half step. u is the full horizontal strength.
def step (s v : F) (z : F × F) : F × F :=
  (z.1+s*(z.2-s*v*z.1), z.2-s*v*z.1)

def invariant (s v x y : F) : F := v*x^2 - s*v*x*y + y^2

theorem substep (s v x y : F) :
    let z := step s v (x,y)
    invariant s v z.1 z.2 = invariant s v x y := by
  simp only [step, invariant]
  grind

theorem work (s v x y j : F) :
    invariant s v (x+j) y - invariant s v x y =
      v*j*(2*x+j-s*y) := by
  unfold invariant
  grind

theorem det (a b c d : F) (h : a*d-b*c=1) (x y : F) :
    let u := a*x+b*y
    let v := c*x+d*y
    (-c)*u^2+(a-d)*u*v+b*v^2 = -c*x^2+(a-d)*x*y+b*y^2 := by
  grind

-- Trace of one horizontal kick followed by two half steps.
theorem trace (s u v : F) :
    let left := step s v (step s v (1, -u))
    let right := step s v (step s v (0, 1))
    left.1 + right.2 = 2-4*s^2*v+s^4*v^2-s*(2-s^2*v)*u := by
  simp only [step]
  grind

-- The two horizontal bands solve this quadratic. g labels the parent curl.
theorem bands (r g : F) (h : r^2+g=9) :
    (3-r)*(3+r) = g := by grind

-- Decompose the horizontal integral after the tangent substitution.
theorem factors (s t : F) :
    ((s^2-5)+(s^2-1)*t^2)^2 - 16*(1+t^2) =
      ((s+1)*(s-3)+(s-1)^2*t^2)*((s-1)*(s+3)+(s+1)^2*t^2) := by
  grind

end ReciprocalSeam.LayerCharge
