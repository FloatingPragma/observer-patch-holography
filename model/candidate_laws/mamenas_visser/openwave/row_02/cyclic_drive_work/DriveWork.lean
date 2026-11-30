import Mathlib.Data.Int.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Logic.Function.Iterate
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.CyclicDriveWork

/-- The guard keeps both work-store levels within the finite ladder and
    makes the optical-plus-store integer ledger balance without wraparound. -/
theorem guarded_store_word {top a b k : ℤ}
    (lower : max 0 (b - a) ≤ k) (upper : k ≤ min top (top - (a - b))) :
    (0 ≤ k ∧ k ≤ top) ∧ (0 ≤ k + a - b ∧ k + a - b ≤ top) ∧
      a + k = b + (k + a - b) := by
  have startLower := (le_max_left 0 (b - a)).trans lower
  have startUpper := upper.trans (min_le_left top (top - (a - b)))
  have stopLower := (le_max_right 0 (b - a)).trans lower
  have stopUpper := upper.trans (min_le_right top (top - (a - b)))
  exact ⟨⟨startLower, startUpper⟩, ⟨by omega, by omega⟩, by omega⟩

/-- An exact native turn followed by its inverse cancels the two signed work
    changes for any fixed dial evaluated immediately before and after each. -/
theorem inverse_turn_work {X A : Type*} [AddCommGroup A] (dial : X → A)
    (turn inverse : X → X) (returns : Function.LeftInverse inverse turn) (input : X) :
    (dial (turn input) - dial input) +
      (dial (inverse (turn input)) - dial (turn input)) = 0 := by
  rw [returns input]
  abel

/-- Equal measured optical loss and store gain leave the inferred material
    energy change equal to the independently supplied work in a total ledger. -/
theorem allocation_iff {opticalLoss storeGain materialGain driveWork : ℝ}
    (stored : storeGain = opticalLoss) :
    opticalLoss + driveWork = storeGain + materialGain ↔ driveWork = materialGain := by
  rw [stored, add_right_inj]

/-- The same phase, optical and store records admit zero material gain or
    phase-sized material gain when the separate work input is unknown. -/
theorem phase_allocation_ambiguity {opticalLoss storeGain phaseGain : ℝ}
    (phase : phaseGain = opticalLoss) (stored : storeGain = opticalLoss)
    (nonzero : opticalLoss ≠ 0) :
    (opticalLoss + 0 = storeGain + 0) ∧
      (opticalLoss + phaseGain = storeGain + phaseGain) ∧ 0 ≠ phaseGain := by
  rw [stored, phase]
  exact ⟨rfl, rfl, nonzero.symm⟩

/-- A single checked store-lift intertwining extends through any finite pulse
    sequence, after which the paired-word decoder gives the reduced output. -/
theorem repeated_store_reduction {Logical Full : Type*}
    (lift : Logical → Full) (read : Full → Logical)
    (logicalStep : Logical → Logical) (fullStep : Full → Full)
    (onePulse : Function.Semiconj lift logicalStep fullStep)
    (retract : Function.LeftInverse read lift) (pulses : ℕ) (input : Logical) :
    read ((fullStep^[pulses]) (lift input)) = (logicalStep^[pulses]) input := by
  rw [← onePulse.iterate_right pulses input, retract]

end OPH.MamenasVisser.CyclicDriveWork
