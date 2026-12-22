import Mathlib

namespace SourceRemovedField

/-- The material and field records balance after both signed local payments
are removed. A residue-free positive pair measures the same rung at both ends. -/
theorem corrected_pair
    (entry delivered remaining residual sourceAfter sourceReserveBefore sourceReserveAfter
      pickupAfter pickupReserveBefore pickupReserveAfter : ℤ)
    (field : entry = delivered + remaining + residual)
    (sourceTurn : sourceAfter + sourceReserveAfter = remaining + sourceReserveBefore)
    (pickupTurn : pickupAfter + pickupReserveAfter = delivered + pickupReserveBefore) :
    entry - sourceAfter - (sourceReserveAfter - sourceReserveBefore) =
      pickupAfter - (pickupReserveBefore - pickupReserveAfter) + residual := by
  omega

/-- Enrolling the rung-one part of a formed packet multiplies its probability
by the conditional capture probability, including all refusals. -/
def qualifiedArrival (oneRung capture : ℚ) : ℚ :=
  oneRung * capture

theorem source_removed (capture : ℚ) : qualifiedArrival 0 capture = 0 := by
  simp [qualifiedArrival]

theorem split_action (oneRung : ℚ) : qualifiedArrival oneRung 0 = 0 := by
  simp [qualifiedArrival]

/-- A constancy across the copied native word does not cancel a separately
metered gain that changes when the source input is removed. -/
theorem paired_excess (wordWork oneRung capture : ℚ) :
    (wordWork + qualifiedArrival oneRung capture) -
      (wordWork + qualifiedArrival 0 capture) = qualifiedArrival oneRung capture := by
  simp [qualifiedArrival]

end SourceRemovedField
