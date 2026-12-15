import Init

/-!
Scalar identities behind the connector, the work measurement and the common shift.
-/
namespace ReciprocalSeam.ElectricSource
open Lean.Grind
variable {F : Type} [CommRing F]

theorem connector (a b q : F) :
    (a+q)^2+(b+q)^2-(a^2+b^2) = 2*q*(a+b+q) := by grind

theorem selects (a b q : Int) (hq : q ≠ 0)
    (h : (a+q)^2+(b+q)^2 = a^2+b^2) : q = -(a+b) := by
  have hp : 2*q*(a+b+q) = 0 := by rw [← connector, h]; omega
  have hz : a+b+q = 0 :=
    (Int.mul_eq_zero.mp hp).resolve_left (Int.mul_ne_zero (by decide) hq)
  omega

theorem supply (a b : F) :
    a^2+b^2-((a-1)^2+(b-1)^2) = 2*(a+b-1) := by grind

theorem work (battery blank pair energy gain sign : F)
    (trace : blank+pair = 1)
    (conserved : battery = battery*blank+energy+gain*sign) :
    energy = battery*pair-gain*sign := by grind

theorem joint (base left right : F) :
    (base+left)+(base+right)-base = base+left+right := by grind

theorem chargeOdd (price bias q : F) :
    (price+bias*q)+(price+bias*(-q)) = 2*price := by grind

end ReciprocalSeam.ElectricSource
