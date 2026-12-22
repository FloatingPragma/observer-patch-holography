import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeHandedField

noncomputable def sameSign (phase : ℝ) : ℝ := (1 + Real.cos phase) / 2

/-- Without an oriented reference, the native sign cannot distinguish
opposite phases on the two-placement cold span. -/
theorem zero_bias_even (phase : ℝ) :
    sameSign (-phase) = sameSign phase := by
  simp [sameSign]

/-- An oriented reference makes the ordinary sign difference odd in the
link phase. Its average retains the corresponding even component. -/
theorem opposite_references_odd (bias phase : ℝ) :
    sameSign (bias - phase) - sameSign (bias + phase)
      = Real.sin bias * Real.sin phase := by
  unfold sameSign
  rw [Real.cos_sub, Real.cos_add]
  ring

theorem opposite_references_even (bias phase : ℝ) :
    (sameSign (bias - phase) + sameSign (bias + phase)) / 2
      = (1 + Real.cos bias * Real.cos phase) / 2 := by
  unfold sameSign
  rw [Real.cos_sub, Real.cos_add]
  ring

/-- The selected endpoint generator has a constant energy increment
per directed charge on its two cold placements. -/
theorem selected_midpoint_work (baseline voltage old new : ℝ) :
    (baseline + voltage * new) - (baseline + voltage * old)
      = ((voltage + voltage) / 2) * (new - old) := by
  ring

/-- Full return leaves zero selected generator work. Refused return
retains exactly the work associated with outstanding charge. -/
theorem selected_outstanding_work (voltage initial held terminal : ℝ) :
    voltage * (held - initial) + voltage * (terminal - held)
      = voltage * (terminal - initial) := by
  ring

/-- A swap that changes the selected generator's energy cannot commute
with it on both cold placements. -/
theorem selected_noncommuting (first second : ℝ) (h : first ≠ second) :
    second - first ≠ 0 := by
  intro zero
  apply h
  linarith

end OPH.MamenasVisser.NativeHandedField
