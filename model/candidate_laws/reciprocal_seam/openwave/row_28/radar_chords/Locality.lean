import Mathlib

/-!
An observer readout is allowed to use any function of the agreed records.
When two charts give equal records after matching the observer roles, no
such readout can return their different fixed-capacity amplitudes. The
equality of records and the independent common scale are explicit inputs.
-/

namespace OPH.ReciprocalSeam.OW28

theorem equal_records_exclude_level_amplitude_readback
    {Record : Type*} {r₁ r₂ : Record} (same : r₁ = r₂)
    {lo hi : ℕ} (levels : lo < hi) {K : ℝ} (positive : 0 < K) :
    ¬ ∃ read : Record → ℝ, read r₁ = K / 4 ^ lo ∧ read r₂ = K / 4 ^ hi := by
  have hpower : (4 : ℝ) ^ lo < 4 ^ hi :=
    pow_lt_pow_right₀ (by norm_num) levels
  have hrate : K / (4 : ℝ) ^ hi < K / 4 ^ lo :=
    div_lt_div_of_pos_left positive (by positivity) hpower
  rintro ⟨read, left, right⟩
  have heq : K / (4 : ℝ) ^ lo = K / 4 ^ hi :=
    left.symm.trans ((congrArg read same).trans right)
  exact (ne_of_gt hrate) heq

end OPH.ReciprocalSeam.OW28
