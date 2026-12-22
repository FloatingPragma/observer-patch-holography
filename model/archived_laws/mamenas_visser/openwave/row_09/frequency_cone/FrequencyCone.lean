import OPHScreen.ClockedMatterWaveRecords

namespace OPH.MamenasVisser.FrequencyCone

open scoped BigOperators

/-- On an even guide the two complementary plates exchange at opposing bins.
The pooled negative count of a localized mark is half the complete census. -/
theorem paired_negative {ι : Type*} [Fintype ι] (p m acrossP acrossM : ι → ℝ)
    (swapP : ∀ i, acrossP i = m i) (swapM : ∀ i, acrossM i = p i) :
    2 * (∑ j, (m j + acrossM j)) =
      ∑ j, (p j + m j + (acrossP j + acrossM j)) := by
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => by rw [swapP, swapM]; ring)

/-- Positive-band clock on the same finite shell as the OPH phase theorem. -/
theorem finite_shell (e q g : ℝ) (h : Real.cos e = Real.cos g * Real.cos q) :
    Real.sin (e / 2) ^ 2 = Real.sin (g / 2) ^ 2 +
        Real.cos g * Real.sin (q / 2) ^ 2 := by
  have h₁ : Real.cos e = Real.cos (Real.pi / 2) * Real.cos (Real.pi / 2 - g) +
      Real.sin (Real.pi / 2) * Real.sin (Real.pi / 2 - g) * Real.cos q := by
    simpa [Real.cos_pi_div_two, Real.sin_pi_div_two, Real.sin_sub] using h
  have hs := OPH.ClockedMatterWave.lattice_phase_shell h₁
  rw [show Real.pi / 2 - (Real.pi / 2 - g) = g by ring] at hs
  simpa [Real.sin_pi_div_two, Real.cos_pi_div_two, Real.sin_sub] using hs

/-- Lower null coordinate on a positive temporal branch with outer-zone wave number. -/
theorem positive_branch_order {e p c : ℝ} (he₀ : 0 ≤ e) (heπ : e ≤ Real.pi)
    (hp₀ : 0 ≤ p) (hpπ : p ≤ Real.pi) (hc : c < 1)
    (shell : Real.cos e = c * Real.cos p) :
    (p < Real.pi/2 → p < e) ∧ (Real.pi/2 < p → e < p) := by
  constructor
  · intro h
    have pos : 0 < Real.cos p := Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], h⟩
    by_contra! contrary
    have compare := Real.cos_le_cos_of_nonneg_of_le_pi he₀ hpπ contrary
    nlinarith [mul_pos (sub_pos.mpr hc) pos]
  · intro h
    have neg : Real.cos p < 0 := Real.cos_neg_of_pi_div_two_lt_of_lt h (by linarith [Real.pi_pos])
    by_contra! contrary
    have compare := Real.cos_le_cos_of_nonneg_of_le_pi hp₀ heπ contrary
    nlinarith [mul_neg_of_pos_of_neg (sub_pos.mpr hc) neg]

/-- The measured signs yield a spacelike principal pair beyond the crossing. -/
theorem outer_spacelike (e p : ℝ) (he : 0 < e) (h : e < p) :
    e-p < 0 ∧ 0 < e+p ∧ e^2-p^2 < 0 := by
  refine ⟨by linarith, by linarith, ?_⟩
  nlinarith [mul_neg_of_neg_of_pos (sub_neg.mpr h) (show 0 < e+p by linarith)]

/-- In a chart timed by K real services of a positive second hand, the
guide period and the native source exposure give a rate ratio 1/K. -/
theorem guide_source_rate (g hand K : ℝ) (hg : g ≠ 0) (hh : hand ≠ 0) (hK : K ≠ 0) :
    (g / (K*hand)) / (g / hand) = 1/K := by
  field_simp

end OPH.MamenasVisser.FrequencyCone
