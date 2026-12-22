import Mathlib.Tactic

namespace OPH.MamenasVisser.SameCycleChargeStandard

def connected (blank left right pair : ℝ) : ℝ := pair - left - right + blank

/-- A separate signed reference comparison supplies precisely the credit
needed to recover the held source work in that reference's convention. -/
theorem held_source_from_work (source field opening startRef endRef : ℝ) :
    source + field + opening + endRef - startRef - opening - field + (startRef - endRef)
      = source := by
  ring

/-- The signed return cut recovers the same held source term. -/
theorem refunded_source_from_work (source field reset startRef endRef : ℝ) :
    reset - (reset - (source + field + endRef - startRef)) - field + (startRef - endRef)
      = source := by
  ring

/-- A uniform extra cost per mark cancels from a transition when the
combined stock and reference conserve their total charge. -/
theorem shared_offset_in_transfer
    (oldEnergy newEnergy oldStock newStock oldRef newRef offset : ℝ)
    (conserved : oldStock + oldRef = newStock + newRef) :
    (newEnergy + offset * (newStock + newRef)) -
        (oldEnergy + offset * (oldStock + oldRef))
      = newEnergy - oldEnergy := by
  rw [conserved]
  ring

/-- A terminal energy comparison across different combined inventories
has an arbitrary contribution from a common per-mark energy assignment. -/
theorem shared_offset_across_inventories
    (oldEnergy newEnergy oldTotal newTotal offset : ℝ) :
    ((newEnergy + offset * newTotal) - (oldEnergy + offset * oldTotal)) -
        (newEnergy - oldEnergy)
      = offset * (newTotal - oldTotal) := by
  ring

/-- A genuine change of single loading work affects neither connected
cost when the same increment enters for every added mark. -/
theorem additive_offset_cancels_in_connected
    (blank left right pair offset : ℝ) :
    connected blank (left + offset) (right + offset) (pair + 2 * offset)
      = connected blank left right pair := by
  unfold connected
  ring

/-- The two-slot reference curvature contributes to raw connected work.
The separate population calibration removes it. -/
theorem reference_curvature
    (blank left right pair ref₀ ref₁ ref₂ : ℝ) :
    connected blank (left + ref₁ - ref₂) (right + ref₁ - ref₂)
        (pair + ref₀ - ref₂)
      = connected blank left right pair + (ref₂ - 2 * ref₁ + ref₀) := by
  unfold connected
  ring

/-- A change confined to the paired cut survives the connected contrast. -/
theorem paired_offset_resolved (blank left right pair debit : ℝ) :
    connected blank left right (pair + debit) = connected blank left right pair + debit := by
  unfold connected
  ring

end OPH.MamenasVisser.SameCycleChargeStandard
