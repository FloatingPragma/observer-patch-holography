import Init

/-!
Scalar checks for the native electric control and a separate experiment
on six unoriented axes. The sector and permutation proofs are in the
companion calculation.
-/
namespace ReciprocalSeam.ChargedWords
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Difference of squared fluxes on a charge −3 exchange. -/
theorem voltage (f : F) : (f-3)^2-f^2 = 3*(3-2*f) := by
  grind

/-- At every launch the colour control changes both endpoint prices equally. -/
theorem mimic (a b : F) :
    (4+1)^2*a+4^2*b - ((0-3)^2*a+0^2*b) = 16*(a+b) := by
  grind

/-- The measured squared frequencies at fields zero and one predict
the balanced comparison and the independent field minus one. -/
theorem forecast (a b k z : F)
    (ha : a = z + 9*k) (hb : b = z + k) :
    9*b-a = 8*z ∧ 3*a-2*b = z + 25*k := by
  rw [ha, hb]
  constructor <;> grind

/-- Eliminate an unknown contrast from the first two counts. -/
theorem arrivals (a s : F) :
    a*(4*(a*s)-4*a*s*(1-s)) = 4*(a*s)^2 := by
  grind

/-- Work relative to the mean of the parking sites. -/
theorem bills (d h g z x n b : F) :
    (d+h*(2*z-1)+2*g*(1-x+n)-(d+h+2*g*(1-b))) +
    (d+h*(2*z-1)+2*g*(1-x+n)-(d-h+2*g*(1-b))) =
    2*(h*(2*z-1)+2*g*(n+b-x)) := by
  grind

/-- Square the normalised axis overlap without introducing division. -/
theorem tilt (r q : F) :
    (1+q*r)^2 + (q-r)^2 = (1+q^2)*(1+r^2) := by
  grind

/-- Two copies of the same exchange sign cancel. -/
theorem separate (x : F) (hx : x = 1 ∨ x = -1) : x*x = 1 := by
  rcases hx with h|h <;> rw [h] <;> grind

/-- Closed sign on a triangle is independent of the three endpoint conventions. -/
theorem triangle (x y z a b c : F)
    (ha : a^2 = 1) (hb : b^2 = 1) (hc : c^2 = 1) :
    (a*x*b)*(b*y*c)*(c*z*a) = x*y*z := by
  calc
    _ = a^2*b^2*c^2*(x*y*z) := by grind
    _ = x*y*z := by rw [ha, hb, hc]; grind

end ReciprocalSeam.ChargedWords
