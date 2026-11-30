import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Int.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

open scoped BigOperators

namespace OPH.MamenasVisser.ReleasedEnergyReceiver

/-- A guarded hot receiver gains exactly the amount debited from the switch.
    Both initial and terminal words fit in their finite ladders. -/
theorem guarded_receiver_store {receiver switch d receiverTop switchTop : ℤ}
    (deposit : 0 ≤ d) (receiverCold : 0 ≤ receiver)
    (receiverRoom : receiver + d ≤ receiverTop) (switchFuel : d ≤ switch)
    (switchRoom : switch ≤ switchTop) :
    (0 ≤ receiver ∧ receiver ≤ receiverTop) ∧
    (0 ≤ receiver + d ∧ receiver + d ≤ receiverTop) ∧
    (0 ≤ switch ∧ switch ≤ switchTop) ∧
    (0 ≤ switch - d ∧ switch - d ≤ switchTop) ∧
    (receiver + d - receiver = d ∧ switch - (switch - d) = d) ∧
    receiver + switch = (receiver + d) + (switch - d) := by
  exact ⟨⟨receiverCold, by omega⟩, ⟨by omega, receiverRoom⟩,
    ⟨by omega, switchRoom⟩, ⟨by omega, by omega⟩, ⟨by omega, by omega⟩, by omega⟩

/-- On the guarded signed bins, the material gives its winding to the idle
    support. If the support reads zero charge on both sides of a conserved
    charge ledger, the material retains its recorded charge count. -/
theorem momentum_and_charge_handoff (m : ℤ) {before after : ℕ}
    (charge : before + 0 = after + 0) :
    m + 0 = 0 + m ∧ (0 - m, m - 0) = (-m, m) ∧ before = after := by
  simpa using charge

/-- Complete energy accounting relates the lost material energy to the
    receiver gain, the switch loss and all other apparatus gains. The ledger
    is a premise on the same independently calibrated comparison. -/
theorem material_loss_of_total_balance {ι : Type*} (ports : Finset ι)
    (otherBefore otherAfter : ι → ℝ)
    {materialBefore materialAfter receiverBefore receiverAfter switchBefore switchAfter : ℝ}
    (balance : materialBefore + receiverBefore + switchBefore + (∑ i ∈ ports, otherBefore i) =
      materialAfter + receiverAfter + switchAfter + (∑ i ∈ ports, otherAfter i)) :
    materialBefore - materialAfter = (receiverAfter - receiverBefore) -
      (switchBefore - switchAfter) + (∑ i ∈ ports, (otherAfter i - otherBefore i)) := by
  rw [Finset.sum_sub_distrib]
  linarith only [balance]

/-- When the measured receiver gain equals the switch loss, a complete ledger
    would identify the material loss with the unmeasured net apparatus gain.
    Determining the material loss then requires a separate reading of that gain. -/
theorem cancel_measured_ports {materialLoss receiverGain switchLoss otherGain : ℝ}
    (measured : receiverGain = switchLoss) :
    materialLoss + switchLoss = receiverGain + otherGain ↔ materialLoss = otherGain := by
  rw [measured]
  constructor <;> intro equality <;> linarith only [equality]

end OPH.MamenasVisser.ReleasedEnergyReceiver
