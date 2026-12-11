import Std

namespace ReciprocalSeam.RimSinglet

abbrev Colour := Fin 3

def delta (a b : Colour) : Int := if a = b then 1 else 0

/-- Oriented determinant of three native colours in the same local calibration. -/
def eps (a b c : Colour) : Int :=
  if a = b ∨ b = c ∨ c = a then 0 else if (a.val + 1) % 3 = b.val then 1 else -1

def sumColour (f : Colour → Int) : Int := f 0 + f 1 + f 2

/-- Contract one independently uniform spectator. Divide the left side by 18
(singlet norm squared six and spectator dimension three). The right side then
has every matrix element of one ninth of the antisymmetric pair projector. -/
theorem pairEffect : ∀ a b d e : Colour,
    sumColour (fun c => eps a b c * eps d e c) =
      delta a d * delta b e - delta a e * delta b d := by decide

/-- Contract the two colours held in common by the two three-owner readers.
Each normalized determinant has amplitude 1/√6 on its six orders, so their
amplitude overlap on the remaining colour is the identity divided by three. -/
theorem shiftedOverlap : ∀ a d : Colour,
    sumColour (fun b => sumColour (fun c => eps a b c * eps b c d)) = 2 * delta a d := by
  decide

end ReciprocalSeam.RimSinglet
