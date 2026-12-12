import Mathlib.Data.Nat.Basic

/-! Scalar implications for a serial receiver with one seal.
The planar detour, draw law and admission policy are explicit premises. -/

namespace ReciprocalSeam.ChargeRoutes.Lifetime

/-- Before discovery number k+1, the initial vertex exposed at most
six trials. Each previous missing edge added at most five. -/
theorem trials {before k remaining : ℕ}
    (queue : before + remaining ≤ 6 + 5 * k) (active : 0 < remaining) :
    before + 1 ≤ 5 * (k+1) + 1 := by omega

/-- Removing one or more failed crossings and inserting at most 43,990
working crossings preserves a path budget with a surcharge for failures. -/
theorem detour {length failed next rest : ℕ}
    (new : next + 1 ≤ length + 43990)
    (less : rest < failed) :
    next + 43989 * rest ≤ length + 43989 * failed := by omega

/-- At most one response per version including home and seal, plus
one extra response at a terminal appointment. -/
theorem budget {radius diameter responses : ℕ} (far : radius ≤ diameter)
    (localBound : responses ≤ (radius+1)+1+1) :
    responses ≤ diameter+3 := by omega

/-- At most one local target and at most one omitted final restoration.
Count each other changed and restored home link separately. -/
theorem restore {queries localSlots remote : ℕ} (away : queries ≤ remote+1)
    (payments : 2*remote ≤ localSlots+1) :
    2*queries ≤ localSlots+3 := by omega

/-- The same bound allows multiple fresh windows. More than 10^55
such windows would be necessary at the displayed threshold. -/
theorem renewals {windows perWindow target : ℕ}
    (gap : 10^55 * perWindow < target) (paid : target ≤ windows * perWindow) :
    10^55 < windows := by
  by_contra h
  have step := Nat.mul_le_mul_right perWindow (Nat.le_of_not_gt h)
  omega

end ReciprocalSeam.ChargeRoutes.Lifetime
