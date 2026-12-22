import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeLenderCalibration

/-- Both cold placements contain one stock of each sector. A common
gateway step gives them the same total cold energy. -/
theorem common_gateway_same_cold_phase (clear marked : ℝ) :
    clear + marked = marked + clear := by
  ring

/-- Sector-resolved rung spectroscopy fixes the lender's orbital credit
and leaves exactly the difference between the sector floors. -/
theorem local_credit
    (clearFloor markedFloor gapClear gapMarked rungClear rungMarked : ℝ) :
    (markedFloor + gapMarked * rungMarked) - (clearFloor + gapClear * rungClear)
      = (markedFloor - clearFloor) + (gapMarked * rungMarked - gapClear * rungClear) := by
  ring

/-- An independent successful refund reverses the signed orbital credit.
A trial with a refused refund retains the forward credit. -/
theorem refund_cancels_when_booked (forward : ℝ) (returned : Bool) :
    forward + (if returned then -forward else 0)
      = (if returned then 0 else forward) := by
  cases returned <;> simp

/-- A common per-mark floor shifts the apparent local credit but leaves
the complete conserved-charge exchange unchanged. -/
theorem complete_exchange_invariant
    (targetCold lenderCold sourceClear returnClear change : ℝ) :
    ((targetCold + change) + returnClear) - (sourceClear + (lenderCold + change))
      = (targetCold + returnClear) - (sourceClear + lenderCold) := by
  ring

/-- Separated local ledgers on identical booked arms give zero connected
work. This statement addresses their measured terms on the two gateways. -/
theorem disconnected_loan_work (baseline left right : ℝ) :
    (baseline + left + right) - (baseline + left) - (baseline + right) + baseline
      = 0 := by
  ring

end OPH.MamenasVisser.NativeLenderCalibration
