import Init

/-!
Scalar identities for the ring comparison.
The sums, incidence conditions, mode preparation and clock identification
are established separately.
-/
namespace ReciprocalSeam.ChargedRing
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Test the flow against a voltage, retaining the nonnegative square over the reals. -/
theorem voltage (f v : F) : f^2 = (f-v)^2 + 2*f*v - v^2 := by
  grind

/-- At one donor use charge 9x, donor voltage 5x and rim voltage x. -/
theorem spoke (x : F) :
    2*(9*x)*(5*x)-(5*x)^2-(5*x-x)^2-4*x^2 = 45*x^2 := by
  grind

/-- Each neighbouring sum vanishes at the alternating minimum. -/
theorem neighbours (x y : F) :
    (x-y)^2 + (x+y)^2 = 2*x^2 + 2*y^2 := by
  grind

/-- Raw addition and withdrawal use independent stores, with both signs retained. -/
theorem relative_price (a b c d : F) :
    (c+d-a)-(c-a) = d ∧ (b-(c-d))-(b-c) = d := by
  constructor <;> grind

/-- The neutral kinetic line and two idle comparisons cancel the store and mean. -/
theorem clock (t a c d k : F) :
    2*t*(c+d+k-a) - t*(c-d-a) - t*(c+d-a) - 2*t*k = 2*t*d := by
  grind

/-- Eliminate gain from the two measured moving lines. -/
theorem intercept (x y d g : F) (one : x^2 = d^2+g^2)
    (two : y^2 = d^2+3*g^2) :
    3*x^2-y^2 = 2*d^2 ∧ y^2-x^2 = 2*g^2 := by
  rw [one, two]
  constructor <;> grind

end ReciprocalSeam.ChargedRing
