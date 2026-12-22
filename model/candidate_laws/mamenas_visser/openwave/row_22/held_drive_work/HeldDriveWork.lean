import Mathlib.Tactic

namespace OPH.MamenasVisser.HeldDriveWork

open scoped BigOperators

/-- Separate terminal energy readings close the matter battery ledger even
on outcomes where the battery receives energy from the material. -/
theorem battery_debit (batteryBefore batteryAfter matterBefore
    matterAfter cooled residual : ℝ)
    (drive : batteryBefore + matterBefore = batteryAfter + matterAfter)
    (cold : matterAfter = cooled + residual) :
    batteryBefore - batteryAfter = cooled + residual - matterBefore := by
  linarith

/-- Adding a conditional reserve-to-sink event can preserve every old
detector probability while changing the mean sink's work. This implication
holds even for complete joint material outcomes, indexed by `α`. -/
theorem hidden_sink {α : Type} [Fintype α]
    (p : α → ℝ) (normalized : ∑ a, p a = 1)
    (trigger gap : ℝ) :
    (∀ a, p a * (1 - trigger) + p a * trigger = p a) ∧
      (∑ a, ((p a * (1 - trigger)) * 0 + (p a * trigger) * gap)) =
        trigger * gap := by
  constructor
  · intro a
    ring
  · simp_rw [mul_zero, zero_add, mul_assoc]
    rw [← Finset.sum_mul, normalized, one_mul]

/-- On the commissioned paired controller the kept pair always pays the
sink and the copied mixture pays it on half the trials. Equal matter
and cooldown-sign means leave half the independent switch rung. -/
theorem measured_shared_cost (matter cold gap : ℝ) :
    (matter + cold + gap) - (matter + cold + gap / 2) = gap / 2 := by
  ring

/-- A fixed controller payment cancels in the same paired work comparison. -/
theorem fixed_cost (matter cold gap : ℝ) :
    (matter + cold + gap) - (matter + cold + gap) = 0 := by
  ring

end OPH.MamenasVisser.HeldDriveWork
