import Mathlib.Tactic

namespace OPH.MamenasVisser.RangedStrain

/-- A controller event can only account for terminal work by its actual
material, reservoir and dump readings after its refresh is returned. -/
theorem closed_refresh_work (initial final material dump refresh refund : ℝ)
    (balance : initial - final = material + dump + refresh - refund)
    (restored : refresh = refund) : initial - final = material + dump := by
  linarith

/-- Isotropic dilation changes the volume of an orthogonal fixture
cubically. The symmetric secant of a calibrated linear work response
retains the finite-strain correction. -/
theorem isotropic_work_secant (a lengthVolume q : ℝ)
    (ha : 0 < a) (hv : 0 < lengthVolume) :
    -(2 * a * q) / (lengthVolume * ((1 + a)^3 - (1 - a)^3)) =
      -q / (lengthVolume * (3 + a^2)) := by
  have hf : 3 + a^2 ≠ 0 := ne_of_gt (by positivity)
  have h : lengthVolume * ((1 + a)^3 - (1 - a)^3) =
      2 * a * (lengthVolume * (3 + a^2)) := by ring
  rw [h]
  field_simp [ne_of_gt ha, ne_of_gt hv, hf]

/-- An observer with the same independently measured volume but a
different complete work reading excludes every volume-only potential. -/
theorem distinct_work_at_equal_volume {v₁ v₂ w₁ w₂ : ℝ}
    (same : v₁ = v₂) (different : w₁ ≠ w₂) :
    ¬∃ f : ℝ → ℝ, f v₁ = w₁ ∧ f v₂ = w₂ := by
  rintro ⟨f, h₁, h₂⟩
  exact different (h₁.symm.trans ((congrArg f same).trans h₂))

theorem compensated_volume (t : ℝ) (nonzero : 1 + t ≠ 0) :
    (1 + t) * (1 + t)⁻¹ * 1 = 1 := by
  field_simp

end OPH.MamenasVisser.RangedStrain
