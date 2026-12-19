import Std

/-! A clock step and two freely signed transfer gains in a radial wave reading.
The input inequalities come from the specified calibrated meters. -/
namespace Spindle.WaveStep

open Lean.Grind
variable {F : Type} [CommRing F] [LE F] [LT F] [Std.IsLinearOrder F]
  [Std.LawfulOrderLT F] [OrderedRing F]

/-- Use a lower and an upper reading to cancel the present gain u. -/
theorem cancel_present (a b c d p q g u v : F)
    (lo : a+b*g ≤ u+p*v) (hi : u+q*v ≤ c+d*g) :
    (a-c)+(b-d)*g+(q-p)*v ≤ 0 := by grind

/-- Two such differences with opposite coefficients of the previous
gain v. The weighted intercept and slope come from the measured
contrasts with their errors included. -/
theorem cancel_previous (a b c d e f g v : F)
    (first : a+b*g+c*v ≤ 0) (second : d+e*g+f*v ≤ 0)
    (pos : 0 < c) (neg : f < 0)
    (offset : 0 < c*d-f*a) (slope : 0 ≤ c*e-f*b)
    (step : 0 ≤ g) : False := by
  have one : 0 ≤ (-f)*(-(a+b*g+c*v)) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have two : 0 ≤ c*(-(d+e*g+f*v)) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  have three := OrderedRing.mul_nonneg slope step
  grind

end Spindle.WaveStep
