import Init

/-!
Scalar identities for the two spectral tests in RECOIL.md.
The hypotheses on the unbounded field generator are supplied separately.
-/
namespace ReciprocalSeam.Guide.Recoil
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Integrating this identity over a probability measure with mean m
gives m² times the mean inverse frequency minus m. -/
theorem inverseMoment (x y m : F) (inv : x*y = 1) :
    (x-m)^2*y = x-2*m+m^2*y := by
  have pair : ∀ z : F, z*x*y = z := by
    intro z
    calc
      _ = z*(x*y) := by grind
      _ = z := by rw [inv]; grind
  have one := pair x
  have two := pair m
  grind

/-- Linear combination of two shifted solves from the same input.
Here a and b are the successive inverse factors. -/
theorem rationalFilter (x p r a b : F)
    (first : (x+r)*a = 1) (second : (x+r)*b = a) :
    ((p+r)*b-a)*(x+r)^2 = p-x := by
  have h : b*(x+r)^2 = 1 := by
    calc
      _ = (x+r)*((x+r)*b) := by grind
      _ = 1 := by rw [second, first]
  have k : a*(x+r)^2 = x+r := by
    calc
      _ = (x+r)*((x+r)*a) := by grind
      _ = _ := by rw [first]; grind
  calc
    _ = (p+r)*(b*(x+r)^2) - a*(x+r)^2 := by grind
    _ = _ := by rw [h, k]; grind

/-- A filter in the energy variable can be evaluated by bounded
columns without applying the full generator to either approximation. -/
theorem secondColumn (p r l x a b : F)
    (first : (x+r)*a = 1) (second : (x+r)*b = a) :
    (l-x)*((p+r)*b-a) = (l+r)*((p+r)*b-a)-((p+r)*a-1) := by grind

/-- The nonnegative square controlling the negative extremum of q. -/
theorem extremum (p x r : F) :
    (x+r)^2-4*(p+r)*(x-p) = (x-2*p-r)^2 := by grind

end
end ReciprocalSeam.Guide.Recoil
