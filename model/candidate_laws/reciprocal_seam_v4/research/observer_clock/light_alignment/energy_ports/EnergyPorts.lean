import Init

/-!
Scalar identities for the distributed work detector. The energy domain,
the coherent port operations and the estimates on occupations are in the package.
-/
namespace ReciprocalSeam.Guide.EnergyPorts
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- At a terminal line of price s, multiply the completion of a square
by s. Sum over the real and imaginary components. -/
theorem workGap (s e u z : F) :
    (s-e)*(e*u+z)^2 =
    s*(e*(s-e)*u^2+z^2)-e*((s-e)*u-z)^2 := by grind

/-- Credit improvement in the two-column trial after clearing its norm. -/
theorem mixture (a b c r : F) :
    a + 2*c*r + b*r^2 - (1+r^2)*a = 2*c*r+r^2*(b-a) := by grind

/-- The extra four-count shortfall on a two-line mixture is a variance. -/
theorem prediction (x y p : F) :
    let a := p*x+(1-p)*y
    4*a*(1-a)-4*(p*x*(1-x)+(1-p)*y*(1-y)) = 4*p*(1-p)*(x-y)^2 := by
  dsimp
  grind

/-- Interpolating a shared row between its endpoint phases. -/
theorem endpointGap (a b t : F) :
    t*a^2 + (1-t)*b^2 - (t*a+(1-t)*b)^2 = t*(1-t)*(a-b)^2 := by grind

/-- Drop an unknown signal sign using the sum of three squares. -/
theorem threePorts (a b c : F) :
    3*(a^2+b^2+c^2)-(a+b+c)^2 = (a-b)^2+(a-c)^2+(b-c)^2 := by grind

end

/-- All six preparations are separated at one credit, in millionths. -/
theorem fieldCredit (upper compressed : Nat) (a : upper ≤ 212990) (b : 213800 ≤ compressed) :
    upper < 213500 ∧ 213500 < compressed := by omega

end ReciprocalSeam.Guide.EnergyPorts
