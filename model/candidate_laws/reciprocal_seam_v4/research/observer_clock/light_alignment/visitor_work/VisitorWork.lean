import Init

/-!
Scalar steps in the observer work comparison. The operator ranks
and the spectral enclosures are checked by the interval replay.
-/
namespace ReciprocalSeam.VisitorWork
open Lean.Grind

/-- A trace, four second-period rates and six at each following end. -/
theorem panelSize : 1 + 4 + 6*(23-2) + 1 = 1 + 5^2 + 9^2 + 5^2 := by decide

/-- Opposite displacements leave an invisible reading fixed. -/
theorem hidden {F : Type} [CommRing F] (a b e : F) (zero : b = 0) :
    a + e*b = a - e*b := by grind

/-- Removing the served edge separates the tree. Net crossings at the service
are the change on one side over the entire period. -/
theorem cut {F : Type} [CommRing F] (initial enter leave final : F)
    (balance : final = initial+enter-leave) :
    final-initial = enter-leave := by grind

/-- Only switching changes the total expectation along successive native layers. -/
theorem cycle {F : Type} [CommRing F] (a b c d : F) :
    (b-a)+(c-b)+(d-c) = d-a := by grind

/-- The measured loss of home probability controls the missing weight.
All quantities are represented in millionths with a shared denominator. -/
theorem missing (home weight loss : Nat)
    (bound : home + 12230*weight ≤ 506485*loss) :
    12230*weight ≤ 506485*loss-home := by omega

/-- Linear work bounds add across two nonnegative groups of rays. -/
theorem combine (a b p q : Nat) (left : a ≤ 14*p) (right : b ≤ 14*q) :
    a+b ≤ 14*(p+q) := by omega

end ReciprocalSeam.VisitorWork
