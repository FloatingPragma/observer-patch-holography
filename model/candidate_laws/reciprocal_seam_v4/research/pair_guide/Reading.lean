import Init

/-!
Scalar checks for the battery, the signed contact and the two-arm comparison.
The work and occupation records are for one fixed source booking.
-/
namespace ReciprocalSeam.PairGuide
open Lean.Grind
variable {F : Type} [CommRing F]

theorem power (a b : F) :
    a^2+b^2-((a-1)^2+(b-1)^2) = 2*(a+b-1) := by grind

/-- On the calibration trial a sharp home costs g. -/
theorem signed_price (g o d t : F) (initial : g = 2*g*o+d*t) :
    d*t = g*(1-2*o) := by grind

/-- Conservation includes the switch comparison between blank and occupied arms. -/
theorem residual (price prob gain sign left right extra inv : F)
    (conserved : price = price*(1-prob)+prob*(left+right+extra)+gain*sign)
    (pos : prob*inv = 1) :
    extra = price-left-right-gain*sign*inv := by
  have h : price*inv = (price*(1-prob)+prob*(left+right+extra)+gain*sign)*inv :=
    congrArg (· * inv) conserved
  grind

/-- The sensor identifies an even price sum. Opposite shifts leave it invariant. -/
theorem ambiguity (a b u : F) : (a+u)+(b-u) = a+b := by grind

/-- Derive the unfiltered arrival without prescribing the weight of the upper line. -/
theorem mixture (m h w lo hi energy arrival : F)
    (bill : energy = (1-w)*m+w*h)
    (flight : arrival = (1-w)*lo+w*hi) :
    (h-m)*arrival = (h-energy)*lo+(energy-m)*hi := by grind

/-- The local two-state density has trace one and off-diagonal entries x ± i y. -/
theorem purity (p x y : F) :
    2*(p^2+(1-p)^2+2*(x^2+y^2)) = 1+(2*p-1)^2+(2*x)^2+(2*y)^2 := by grind

/-- The four reversal readings isolate the part that needs both active contacts. -/
theorem four_settings (base left right joint : F) :
    (base+left+right+joint)-(base+left)-(base+right)+base = joint := by grind

end ReciprocalSeam.PairGuide
