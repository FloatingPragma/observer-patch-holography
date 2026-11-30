import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.MaterialContact

/-- The kept diagonal amplitude of a signed two-stock comparison has a
stay contribution and a swap contribution only for equal input labels. -/
noncomputable def returned (same : Bool) (sign : ℝ) : ℝ :=
  (1 + sign * (if same then 1 else 0)) / 2

/-- Each complementary limb sees one aligned and one orthogonal copy.
Their marked plus returns are identical on the fixed work code. -/
theorem complementary_contact :
    returned true 1 * returned false 1 = 1 / 2 ∧
    returned false 1 * returned true 1 = 1 / 2 := by
  norm_num [returned]

/-- Two orthogonal contacts on the same retained sign and work bins
give the different amplitude on the clear or orthogonal-standard arm. -/
theorem orthogonal_control :
    returned false 1 * returned false 1 = 1 / 4 := by
  norm_num [returned]

/-- The real returned amplitudes produce identical quarter-turn lamps.
This applies separately on each complete recorded sign and work bin. -/
theorem real_signed_lamps (contact bypass : ℝ) :
    Complex.normSq ((bypass : ℂ) + Complex.I * (contact : ℂ)) =
      Complex.normSq ((bypass : ℂ) - Complex.I * (contact : ℂ)) := by
  simp [Complex.normSq_apply, Complex.mul_re, Complex.mul_im]

/-- A positive real returned amplitude cannot have the same signed
quadrature as a nonreal scalar acting on that very same reference. -/
theorem nonreal_phase_changes_signed_read (gain : ℝ) (phase : ℂ)
    (supported : gain ≠ 0) (nonreal : phase.im ≠ 0) :
    (phase * (gain : ℂ)).im ≠ 0 := by
  simpa [Complex.mul_im] using mul_ne_zero nonreal supported

end OPH.MamenasVisser.MaterialContact
