import Mathlib.Tactic

namespace OPH.MamenasVisser.CompensatorField

open scoped BigOperators

/-- Independently calibrated single-load field coordinates fix the cross
term of a finite quadratic electric work register. -/
theorem connected_field_energy {ι : Type*} (s : Finset ι) (a b : ι → ℝ) :
    (∑ e ∈ s, (a e + b e)^2 / 2) - (∑ e ∈ s, (a e)^2 / 2)
        - (∑ e ∈ s, (b e)^2 / 2) = ∑ e ∈ s, a e * b e := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro e _
  ring

/-- An independently booked current on the same oriented incidence
sees the same electric work for every redistribution with equal
divergence, provided the read field is a gradient. -/
theorem gradient_work_from_divergence {V E : Type*} [Fintype V] [Fintype E]
    (d : V → E → ℝ) (voltage : V → ℝ) (current : E → ℝ) :
    (∑ e, (∑ v, d v e * voltage v) * current e)
        = ∑ v, voltage v * (∑ e, d v e * current e) := by
  simp only [Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro v _
  apply Finset.sum_congr rfl
  intro e _
  ring

/-- Taking the difference of two midpoint loading reads isolates the
field already present before the second loading. -/
theorem midpoint_connected {E : Type*} [Fintype E]
    (a b current : E → ℝ) :
    (∑ e, ((a e + (a e + b e)) / 2) * current e)
        - (∑ e, b e / 2 * current e) = ∑ e, a e * current e := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro e _
  ring

/-- A separately recorded drive debit can shift the active-pair work
while every electric correction containing a reference stays fixed. -/
theorem drive_changes_contrast (active left right parked drive : ℝ) :
    ((active + drive) - left - right + parked)
        - (active - left - right + parked) = drive := by
  ring

end OPH.MamenasVisser.CompensatorField
