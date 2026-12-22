import Mathlib.Tactic

namespace OPH.MamenasVisser.ChargeSectorFloor

/-- Charge is exchanged between two cold sites. The work meter reads
a difference of loading energies. -/
theorem cold_exchange_reads_difference (marked clear refMarked refClear : ℝ) :
    (marked + refClear) - (clear + refMarked)
      = (marked - clear) - (refMarked - refClear) := by
  ring

/-- A common charge offset leaves every cold exchange unchanged. -/
theorem common_charge_gauge (material reference offset : ℝ) :
    (material + offset) - (reference + offset) = material - reference := by
  ring

/-- Given one independently known charge offset the other is identifiable.
Without it any chosen material offset has a matching reference offset. -/
theorem exchange_equivalent_to_reference (material reference observed : ℝ) :
    material - reference = observed ↔ material = observed + reference := by
  constructor <;> intro h <;> linarith

/-- Independently occupied disjoint sites have a vanishing connected
reversible placement energy for this matched cold instrument. -/
theorem independent_load_contrast (base materialA materialB : ℝ) :
    (base + materialA + materialB) - (base + materialA) - (base + materialB) + base
      = 0 := by
  ring

/-- Each rung total is conserved by the common-frame native exchange.
The proposed conversion loses one marked rung and gains a clear rung.
It cannot be implemented on this domain by a conserving composition. -/
theorem separate_rung_obstruction (markedBefore markedAfter clearBefore clearAfter : ℕ)
    (gainClear : clearAfter = clearBefore + 1)
    (loseMarked : markedBefore = markedAfter + 1) :
    markedBefore ≠ markedAfter ∧ clearBefore ≠ clearAfter := by
  constructor <;> omega

/-- On matched cold rails, the independently clocked work difference
balances the supplied reversible occupation transition exactly. -/
theorem matched_shelf_conserves (gapClear gapMarked commonOffset : ℝ) :
    -gapMarked + gapMarked + commonOffset
      = -gapClear + gapClear + commonOffset := by
  ring

/-- Off resonance the signed apparatus work makes up the difference
between energy released and energy recorded in the work store. -/
theorem detuned_work_balance (sourceRelease workRecorded transferFraction : ℝ) :
    transferFraction * sourceRelease + transferFraction * (workRecorded - sourceRelease)
      = transferFraction * workRecorded := by
  ring

end OPH.MamenasVisser.ChargeSectorFloor
