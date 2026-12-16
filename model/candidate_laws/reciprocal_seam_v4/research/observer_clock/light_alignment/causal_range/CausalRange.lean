import Init

/-!
Scalar implications of the two one-count tests. The message, clock and position
hypotheses and the identification with a free branch are stated in README.md.
-/
namespace ReciprocalSeam.Guide.CausalRange
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Three diagonal Bloch responses of an amplitude expanded on I, X, Y, Z.
Apply separately to the real and imaginary parts. -/
theorem signedAxes (a b c d : F) :
    (a^2+b^2-c^2-d^2)+(a^2-b^2+c^2-d^2)+(a^2-b^2-c^2+d^2) =
    3*a^2-(b^2+c^2+d^2) := by grind

/-- The gap to the maximum recoil per edge splits into a shortfall
in length and an odd-sign probability, both nonnegative for a causal step. -/
theorem recoilGap (limitSq stepSq p q odd : F) :
    limitSq*(p+q)-stepSq*(p+q-2*odd) =
    (limitSq-stepSq)*(p+q)+2*stepSq*odd := by grind

end

/-- In a common fixed-point time unit, two directions eliminate an
arbitrary offset. Include at most m motion of each receiving endpoint. -/
theorem reciprocal (distance offset duration m : Int)
    (outbound : distance ≤ duration + offset + m)
    (inbound : distance ≤ duration - offset + m) :
    distance ≤ duration + m := by omega

/-- Both rates are at most .786. Work and rate use thousandths.
Even twice the static link bound falls short of three axes. -/
theorem fast (e g : Nat) (credit : e ≤ 218) (rate : g ≤ 786) :
    3*e*g < 1000000 ∧ 4*(3*e*g) < 3000000 := by
  have bound := Nat.mul_le_mul credit rate
  rw [Nat.mul_assoc]
  omega

/-- At the lower rate even twice the link bound misses one axis. -/
theorem slow (e g : Nat) (credit : e ≤ 185) (rate : g ≤ 393) :
    4*(3*e*g) < 1000000 := by
  have bound := Nat.mul_le_mul credit rate
  rw [Nat.mul_assoc 3 e g]
  omega

end ReciprocalSeam.Guide.CausalRange
