import Mathlib.Tactic

namespace OPH.MamenasVisser.LenderFieldLedger

/-- Real analyzer coefficients commute with conjugation. This property
holds after composing any number of real native gates. -/
theorem real_analyzer_conjugates {ι : Type*} (s : Finset ι)
    (a : ι → ℝ) (z : ι → ℂ) :
    (starRingEnd ℂ) (∑ i ∈ s, (a i : ℂ) * z i)
      = ∑ i ∈ s, (a i : ℂ) * (starRingEnd ℂ) (z i) := by
  simp

/-- Any native intensity is unchanged when its amplitude is conjugated. -/
theorem native_intensity_even (z : ℂ) :
    ‖(starRingEnd ℂ) z‖ ^ 2 = ‖z‖ ^ 2 := by
  simp

/-- A handed quadrature resolves the sign lost in the intensity. -/
theorem handed_pickup_odd (z : ℂ) :
    ((starRingEnd ℂ) z).im = -z.im := by
  simp

/-- The independently read initial and final field determine the electric
part of the midpoint work for an enacted transfer. -/
theorem measured_midpoint_work (initial final current : ℝ)
    (h : final - initial = current) :
    (initial + final) / 2 * current = final ^ 2 / 2 - initial ^ 2 / 2 := by
  rw [← h]
  ring

/-- A complete refund reverses the transfer work. -/
theorem restored_field_refunds (initial held : ℝ) :
    (initial + held) / 2 * (held - initial) +
      (held + initial) / 2 * (initial - held) = 0 := by
  ring

/-- The same recorded current can require different midpoint work when
the independently prepared initial field differs. -/
theorem midpoint_bias_changes_work (a b current : ℝ) :
    ((b + (b + current)) / 2) * current -
        ((a + (a + current)) / 2) * current = (b - a) * current := by
  ring

end OPH.MamenasVisser.LenderFieldLedger
