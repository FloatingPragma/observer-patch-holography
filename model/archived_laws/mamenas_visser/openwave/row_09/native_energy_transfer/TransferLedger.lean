import Mathlib

namespace OPH.MamenasVisser.NativeNeutralTransfer

/-- Commuting branch operators and a complete instrument preserve the energy
    effect. The left operators are the branch adjoints in the application. -/
theorem conserved_effect {ι R : Type*} [Fintype ι] [Ring R]
    (E : R) (left right : ι → R)
    (complete : ∑ i, left i * right i = 1)
    (commute : ∀ i, E * right i = right i * E) :
    ∑ i, left i * E * right i = E := by
  calc
    ∑ i, left i * E * right i = ∑ i, (left i * right i) * E := by
      apply Finset.sum_congr rfl
      intro i _
      rw [mul_assoc, commute, ← mul_assoc]
    _ = (∑ i, left i * right i) * E := (Finset.sum_mul _ _ _).symm
    _ = E := by rw [complete, one_mul]

theorem receiving_gain_equals_source_loss {beforeSource afterSource beforeReceiver afterReceiver : ℝ}
    (balance : beforeSource+beforeReceiver=afterSource+afterReceiver) :
    afterReceiver-beforeReceiver=beforeSource-afterSource := by linarith

theorem unchanged_source_charge_forces_neutral_transfer
    {qs qs' qr qr' : ℝ} (balance : qs+qr=qs'+qr') (same : qs=qs') : qr'=qr := by linarith

end OPH.MamenasVisser.NativeNeutralTransfer
