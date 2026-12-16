import Init

/-!
Scalar identities used by the signed path comparison.
The spectral, sampling and occupied-sector arguments are given in the package.
-/
namespace ReciprocalSeam.PathRecoil
open Lean.Grind
variable {F : Type} [CommRing F]

-- p is the first-stop transfer. c and z are the real and imaginary
-- parts on the initially occupied rail. Each continuation counts all trials.
theorem pulseSign (p c z : F) :
    2*p*((c+z)*(c+z)) - 2*p*((c-z)*(c-z)) = 8*p*c*z := by grind

theorem pulseSum (p c z : F) (unit : c*c+z*z+p = 1) :
    2*p*((c+z)*(c+z)) + 2*p*((c-z)*(c-z)) = 4*p*(1-p) := by grind

-- Write s for sin(tE) and r for the transfer rate. Then E b = r s.
theorem signedSquare (m r E s b : F)
    (spectrum : E*E = m*m+r*r) (transfer : E*b = r*s) :
    E*E*(s*s-b*b) = m*m*(s*s) := by
  calc
    _ = E*E*(s*s)-(E*b)*(E*b) := by grind
    _ = _ := by
      rw [transfer, spectrum]
      grind

theorem reset (m E : F) :
    2*(E-m) + m - (E-m) = E := by grind

-- If d is the empty-minus-single imbalance, a motion fit of E
-- still needs the two costs against the store.
theorem bothCosts (d u E : F) (a : E+d+u = E) (b : E+d-u = E) :
    d+d = 0 ∧ u+u = 0 := by grind

-- The two coherent input probabilities determine the squared exchange term.
theorem split (x y r j : F) :
    1 - (x*y-(r*r+j*j)) - ((1-x)*(1-y)-(r*r+j*j)) =
      x+y-2*x*y+2*(r*r+j*j) := by grind

theorem cancellation (a b c d : F) :
    (a*b-c*d)*(a*b-c*d) - (a*b+c*d)*(a*b+c*d) = -4*a*b*c*d := by grind

end ReciprocalSeam.PathRecoil
