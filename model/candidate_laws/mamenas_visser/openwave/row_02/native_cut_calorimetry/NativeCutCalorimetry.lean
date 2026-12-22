import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeCutCalorimetry

/-- Conjugate circular rails have equal occupations on a real orbital.
With normalized occupation that fixes the mean marked rung. -/
theorem real_orbital_mean_rung (p₀ p₁ p₂ : ℝ)
    (normalized : p₀ + p₁ + p₂ = 1) (conjugate_weights : p₀ = p₂) :
    p₁ + 2 * p₂ = 1 := by
  linarith

/-- A recorded release into two stores and a residual inherits the whole
same-sector rung energy on each balanced event. -/
theorem matched_store_refund (gap : ℝ) (before store₁ store₂ left : ℕ)
    (balance : store₁ + store₂ + left = before) :
    gap * (store₁ : ℝ) + gap * (store₂ : ℝ) + gap * (left : ℝ)
      = gap * (before : ℝ) := by
  have total : (store₁ : ℝ) + (store₂ : ℝ) + (left : ℝ) = (before : ℝ) := by
    exact_mod_cast balance
  rw [← total]
  ring

/-- Independent local spectra suffice for the connected excitation contrast
when the two charged routes and their calibrated stores are disjoint. -/
theorem isolated_rung_work_adds (blank a b : ℝ) :
    (blank + a + b) - (blank + a) - (blank + b) + blank = 0 := by
  ring

/-- Changing the energy by a scalar on a sharp occupation branch only
changes a phase. Its intensity records cannot determine that scalar. -/
theorem booked_phase_preserves_readout (z amplitude : ℂ) (isPhase : ‖z‖ = 1) :
    ‖z * amplitude‖ ^ 2 = ‖amplitude‖ ^ 2 := by
  rw [norm_mul, isPhase, one_mul]

/-- Matching the charge removes the ground energy from the reported
excitation. Comparing to a different charge need not cancel it. -/
theorem excitation_above_same_charge (ground gap : ℝ) (rung : ℕ) :
    (ground + gap * (rung : ℝ)) - ground = gap * (rung : ℝ) := by
  ring

end OPH.MamenasVisser.NativeCutCalorimetry
