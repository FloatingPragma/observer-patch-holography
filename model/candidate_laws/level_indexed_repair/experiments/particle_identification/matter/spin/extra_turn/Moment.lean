import Mathlib.Tactic

namespace OPH.SpinMoment

/-- In units of ℏ², the isotropic squared spin projection for n = 2j. -/
noncomputable def projection (n : ℕ) : ℝ := (n : ℝ) * (n + 2 : ℝ) / 12

variable {ι : Type*} (modes : Finset ι) (w : ι → ℝ) (n : ι → ℕ)

noncomputable def meanProjection : ℝ := ∑ i ∈ modes, w i * projection (n i)

noncomputable def higherWeight : ℝ := ∑ i ∈ modes.filter (fun i => 11 ≤ n i), w i

/-- The representation selection n = 1 or n ≥ 11 is a separate premise.
The sharp multiplier is attained at n = 11. -/
theorem higher_weight_bound (weight : ∀ i ∈ modes, 0 ≤ w i)
    (normalized : ∑ i ∈ modes, w i = 1)
    (selection : ∀ i ∈ modes, n i = 1 ∨ 11 ≤ n i) :
    higherWeight modes w n * (35 / 3) ≤ meanProjection modes w n - 1 / 4 := by
  classical
  calc
    _ = ∑ i ∈ modes, (if 11 ≤ n i then w i else 0) * (35 / 3) := by
      rw [higherWeight, Finset.sum_filter, Finset.sum_mul]
    _ ≤ ∑ i ∈ modes, w i * (projection (n i) - 1 / 4) := by
      apply Finset.sum_le_sum
      intro i hi
      rcases selection i hi with single | high
      · norm_num [single, projection]
      · rw [if_pos high]
        apply mul_le_mul_of_nonneg_left _ (weight i hi)
        have lower : (11 : ℝ) ≤ (n i : ℝ) := by exact_mod_cast high
        have product := mul_nonneg (sub_nonneg.mpr lower)
          (show 0 ≤ (n i : ℝ) + 13 by linarith only [lower])
        unfold projection
        nlinarith only [product]
    _ = _ := by
      simp_rw [mul_sub]
      rw [Finset.sum_sub_distrib, ← Finset.sum_mul, normalized, one_mul, meanProjection]

/-- A measured zero excess forces j = 1/2 on every component of positive
weight in the selected finite mixture. -/
theorem zero_excess_selects_half (weight : ∀ i ∈ modes, 0 ≤ w i)
    (normalized : ∑ i ∈ modes, w i = 1)
    (selection : ∀ i ∈ modes, n i = 1 ∨ 11 ≤ n i)
    (observed : meanProjection modes w n = 1 / 4) {i : ι} (enrolled : i ∈ modes)
    (positive : 0 < w i) : n i = 1 := by
  classical
  rcases selection i enrolled with single | high
  · exact single
  · have bound := higher_weight_bound modes w n weight normalized selection
    have member : i ∈ modes.filter (fun k => 11 ≤ n k) := Finset.mem_filter.mpr ⟨enrolled, high⟩
    have included : w i ≤ higherWeight modes w n := Finset.single_le_sum
      (fun k hk => weight k (Finset.mem_filter.mp hk).1) member
    exfalso
    linarith only [observed, bound, included, positive]

end OPH.SpinMoment
