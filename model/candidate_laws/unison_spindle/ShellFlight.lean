import Std

/-! Exact arithmetic of the shifted timing comparison.
The estimates for geodesics and sign probabilities are separate. -/

namespace Spindle.Flight

/-- Write m = (240b+1)t+20b. In twelfths of a turn, the affine
slope is divisible by the timing denominator. -/
theorem slope (t b : Int) :
    12*((240*b+1)*t+20*b)+1 = (240*b+1)*(12*t+1) := by grind

/-- At every shifted contact the low angle has the same
residue as at the end of the period. -/
theorem contact (t b j : Int) :
    (1+12*b*j)*(12*t+1) = 12*(t+b*j*(12*t+1))+1 := by grind

/-- The extra phase telescopes even when a hand changes owner.
Only the path's leg count multiplies the second coefficient. -/
theorem telescope {K : Type} [Lean.Grind.CommRing K] (a b x y z n : K) :
    (a*(y-x)+n*b)+(a*(z-y)+b) = a*(z-x)+(n+1)*b := by grind

/-- Maximum loss after perturbing the triplet before each contact.
The doublet needs just one further comparison per active period.
Units are 10⁻¹⁸. -/
theorem margin :
    10*120480+32720 < 2*10^6 ∧
    2400000001 > 2*10^9 ∧ 1000*12*10^7 > 49*2400000001 := by decide

/-- The relative error in twice the hyperboloid product after
removing the principal exponential. Here d = exp(-κ f). -/
theorem product {K : Type} [Lean.Grind.CommRing K] (z s d c : K)
    (h : 2*z*(1+s*s)*d = 1+d*d+2*c*s*s*d) :
    2*z*(1+s*s)*d-1 = d*(d+2*c*s*s) := by grind

end Spindle.Flight
