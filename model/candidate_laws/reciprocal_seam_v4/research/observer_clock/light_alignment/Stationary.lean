import Init

/-!
Scalar implications for the occupied guide. The transfer, work and
comparison laws are hypotheses. All equations avoid division.
-/
namespace ReciprocalSeam.Guide.Stationary
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At each corner the same two independent dephasings act on
one scalar record. Interpolation also applies with squared second
overlap for the final work records. -/
theorem corners (x a b c r s : F) :
    (x + a*r + b*s + c*r*s) + (s-1)*(x+a*r) + (r-1)*(x+b*s) +
    (r-1)*(s-1)*x = r*s*(x+a+b+c) := by grind

/-- Eliminate the difference of the two squared currents.
Here y and z are one minus the respective angle cosines. -/
theorem projection (y z s u v : F) (shape : 2-y = s*(2-z))
    (current : v*y = s*u*z) :
    (s*u-v)*y = s*u*(1-s)*(2-z) := by grind

/-- e and m are the squares of the moving and stationary excess.
u and v are squared currents of the reference and the charged pulse.
On the resolved branch y and 2-y are strictly positive. -/
theorem stationary (e m K y z s u v : F)
    (shape : 2-y = s*(2-z)) (current : v*y = s*u*z)
    (work : e*(2-y) = K*y) (rest : m*s = K*(1-s)) :
    y*(2-y)*(e*(s*u-v)-m*s*u) = 0 := by
  have hp := projection y z s u v shape current
  calc
    _ = e*(2-y)*((s*u-v)*y) - (m*s)*u*y*(2-y) := by grind
    _ = 0 := by rw [hp, work, rest, shape]; grind

/-- The measured difference of two moving deposits eliminates
any common price assigned to the occupied guide. -/
theorem price (lo hi base e x y : F)
    (first : lo = base+e*x) (second : hi = base+e*y) :
    (hi-lo) = (y-x)*e ∧ lo*(y-x)+(1-x)*(hi-lo) = (base+e)*(y-x) := by grind

end ReciprocalSeam.Guide.Stationary
