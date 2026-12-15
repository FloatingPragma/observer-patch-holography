import Init

/-!
Scalar identities for the two-station comparison.
The source, matched phase settings and sign weights enter as hypotheses.
-/
namespace ReciprocalSeam.PairConversion
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Difference of squared moduli at opposite reference phases. -/
def contrast (x y u v : F) :=
  ((x+u)^2 + (y+v)^2) - ((x-u)^2 + (y-v)^2)

/-- A sign on one selected contribution cancels every other pair alternative. -/
theorem isolate (x y a b u v : F) :
    contrast x y (a+u) (b+v) - contrast x y (a-u) (b-v) = 8*(x*u + y*v) ∧
    contrast (-y) x (a+u) (b+v) - contrast (-y) x (a-u) (b-v) = 8*(x*v - y*u) := by
  unfold contrast
  constructor <;> grind

/-- Two orientations swap the field prices. A common controller term survives. -/
theorem reverse_fields (a b controller : F) :
    (b-a+controller) + (a-b+controller) = 2*controller := by
  grind

/-- Compensated shifts of the two prices are invisible in a pair comparison. -/
theorem pair_shift (a b shift : F) :
    (a+shift) + (b-shift) = a+b := by
  grind

/-- Both stations lose their conversion coherence at the blank test. -/
theorem two_stations (field conversion blank fired : F) :
    2*field + blank^2*fired - 2*(field+conversion) =
      -2*conversion + blank^2*fired := by
  grind

end ReciprocalSeam.PairConversion
