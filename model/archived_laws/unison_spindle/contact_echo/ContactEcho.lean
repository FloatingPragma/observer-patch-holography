import Std

/-! A diagnostic for a pair of delivered histories.
Only integers on the two ends of the contact enter this comparison.
All time variables in the last statement must first be in common units. -/
namespace Spindle.ContactEcho

def split (n : Nat) (coin : Bool) :=
  if coin then ((n+1)/2, n/2) else (n/2, (n+1)/2)

/-- With the same winner, one extra unit exits through exactly one end. -/
theorem one_wire (n : Nat) (coin : Bool) :
    let a := split n coin
    let b := split (n+1) coin
    (b.1 = a.1+1 ∧ b.2 = a.2) ∨ (b.1 = a.1 ∧ b.2 = a.2+1) := by
  cases coin <;> simp [split] <;> omega

/-- At odd total, toggling the launch decision gives opposite
one-unit differences. -/
theorem launch (n : Nat) (h : n % 2 = 1) :
    let a := split n true
    let b := split n false
    a.1 = b.1+1 ∧ b.2 = a.2+1 := by
  simp [split]
  omega

/-- When opposite discrepancies meet, no downstream discrepancy survives. -/
theorem recombine (a b : Nat) (coin : Bool) :
    split (a+1+b) coin = split (a+(b+1)) coin := by
  have h : a+1+b = a+(b+1) := by omega
  rw [h]

open Lean.Grind
variable {F : Type} [CommRing F]

/-- The conditional mean, multiplied by two. With evenly split
input, the two assignments coincide. At odd input they swap. -/
theorem mean_pair (a b u v : F) :
    (a*u + b*v) + (a*v + b*u) = (a+b)*(u+v) := by grind

/-- Norm loss of a backward averaging step. The squared range
of a gate innovation is at most (a-b)². -/
theorem variance_budget (a b m : F) (h : m+m = a+b) :
    (a-b)^2 = 2*(a^2+b^2-(m^2+m^2)) := by grind

/-- Difference between the two intervals equals the sum of the two leg
intervals. Each clock may have its own arbitrary constant offset. -/
theorem subtract_wait (send receive release back x y : F) :
    ((back+x)-(send+x))-((release+y)-(receive+y)) =
    (receive-send)+(back-release) := by grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- If D bounds both leg durations below, the observations supply
an upper bound on D, even when the legs take different times. -/
theorem range_bound (send receive release back D x y : F)
    (outgoing : D ≤ receive-send) (incoming : D ≤ back-release) :
    D+D ≤ ((back+x)-(send+x))-((release+y)-(receive+y)) := by
  rw [subtract_wait]
  grind

/-- Offsets permit any common lower duration whose double fits the
two measured intervals. The outbound leg can attain the bound. -/
theorem admissible_offset (send receive release back D : F)
    (fits : D+D ≤ (back-send)-(release-receive)) :
    ∃ offset : F, (receive+offset)-send = D ∧ D ≤ back-(release+offset) := by
  exact ⟨send+D-receive, by grind, by grind⟩

/-- Two strict departures ending at the same event cannot both
have the same travel duration, for any constant clock offsets. -/
theorem same_arrival (early late arrival x y : F) (h : early < late) :
    (arrival+y)-(late+x) < (arrival+y)-(early+x) := by grind

/-- A response that requires both decisions cannot be the sum of
two separate contributions and an offset. -/
theorem joint_choice (a b c : Int)
    (h00 : c = 0) (h01 : c+b = 0) (h10 : c+a = 0) : c+a+b ≠ 1 := by omega

end Spindle.ContactEcho
