import Std

/-! Finite algebra of the paired profile test.
The detector assumptions and the general reflection argument
are given in the experiment's derivation. -/

namespace Spindle.Profiles
open Lean.Grind

/-- At an even appointment the coin contributes nothing to either load. -/
theorem even (a b : Nat) (h : (a+b)%2 = 0) :
    (a+b)/2 + (a+b)%2 * 1 = (a+b)/2 + (a+b)%2 * 0 := by
  rw [h]

/-- At either parity the sum over the two possible lower outputs
equals the entering total. Each winner has probability one half. -/
theorem average (a b : Nat) :
    (a+b)/2 + ((a+b)/2 + (a+b)%2) = a+b := by omega

variable {F : Type} [CommRing F]

/-- After subtracting a fixed detector offset, a single profile with
any two signed amplitudes gives zero determinant at any two cuts. -/
theorem one (x y c d u v a b : F) :
    ((c+a*x)-(c+a*u))*((d+b*y)-(d+b*v)) -
    ((c+a*y)-(c+a*v))*((d+b*x)-(d+b*u)) = 0 := by grind

/-- A nonzero near change before a far response is possible,
then a far change, suffices to violate the one-profile restriction. -/
theorem arrival (a b x y : F)
    (early : b*x = 0) (near : a*x ≠ 0) (late : b*y ≠ 0)
    (noZero : ∀ r s : F, r*s = 0 → r = 0 ∨ s = 0) : False := by
  have := noZero b x early
  grind

/-- Reflection through the axis perpendicular to the unit vector (u,v).
A column of the mean normal to (u,v) is unchanged. -/
theorem fixed (u v x y : F) (zero : u*x+v*y = 0) :
    x-2*u*(u*x+v*y) = x ∧ y-2*v*(u*x+v*y) = y := by
  rw [zero]
  grind

theorem isometry (u v x y : F) (unit : u*u+v*v = 1) :
    (x-2*u*(u*x+v*y))^2 + (y-2*v*(u*x+v*y))^2 = x^2+y^2 := by
  have h := congrArg (fun z => z*(u*x+v*y)^2) unit
  grind

theorem reverse (u v a b c d : F) (unit : u*u+v*v = 1) :
    (a-2*u*(u*a+v*c))*(d-2*v*(u*b+v*d)) -
    (b-2*u*(u*b+v*d))*(c-2*v*(u*a+v*c)) = -(a*d-b*c) := by
  have h := congrArg (fun z => z*(a*d-b*c)) unit
  grind

/-- With k unrestricted decisions, a sample with w wins must
contain at least w-k wins among the remaining fair decisions. -/
theorem partial_count (w k free fair : Nat) (count : w = free + fair)
    (bound : free ≤ k) : w-k ≤ fair := by omega

end Spindle.Profiles
