import Mathlib

namespace OpenWave.FullBand

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

/-- A clock label multiplies the same incident amplitude by its calibrated
response. Preparation, opening and all other modes enter the error vector. -/
theorem bin_interval (incoming error : E) (response : ℂ) {lo hi ε : ℝ}
    (live : 0 < ‖response‖) (eno : ‖error‖ ≤ ε)
    (lower : lo ≤ ‖response • incoming + error‖)
    (upper : ‖response • incoming + error‖ ≤ hi) :
    max 0 ((lo - ε) / ‖response‖) ≤ ‖incoming‖ ∧
      ‖incoming‖ ≤ (hi + ε) / ‖response‖ := by
  have h₁ := norm_add_le (response • incoming) error
  have h₂ := norm_sub_le (response • incoming + error) error
  rw [add_sub_cancel_right] at h₂
  rw [norm_smul] at h₁ h₂
  constructor
  · apply max_le (norm_nonneg _)
    apply (div_le_iff₀ live).mpr
    linarith [mul_comm ‖incoming‖ ‖response‖]
  · apply (le_div_iff₀ live).mpr
    linarith [mul_comm ‖incoming‖ ‖response‖]

/-- Probabilities of the disjoint frequency labels add over the entire band.
This holds also for an incoming amplitude with spectator or purification indices. -/
theorem complete_band {ι : Type*} (labels : Finset ι) (response : ι → ℂ)
    (incoming : E) :
    (∑ i ∈ labels, ‖response i • incoming‖ ^ 2) =
      (∑ i ∈ labels, ‖response i‖ ^ 2) * ‖incoming‖ ^ 2 := by
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [norm_smul, mul_pow]

end OpenWave.FullBand
