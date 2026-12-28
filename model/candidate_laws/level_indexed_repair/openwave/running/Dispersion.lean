import Mathlib

/-! A held squared probe scale for the finite positive dispersion kernel.
The common factor 1/(3π) is absorbed into the measured line strengths. -/

namespace FiniteDispersion

variable {ι : Type*} [Fintype ι]

noncomputable def response (s w : ι → ℝ) (offset x : ℝ) : ℝ :=
  offset + ∑ i, w i * (1 / s i - 1 / (s i + x))

noncomputable def slope (s w : ι → ℝ) (x y : ℝ) : ℝ :=
  ∑ i, w i / ((s i + x) * (s i + y))

/-- The same subtraction at both scales cancels from every measured increment. -/
theorem response_sub (s w : ι → ℝ) (offset x y : ℝ)
    (hs : ∀ i, 0 < s i) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    response s w offset y - response s w offset x = (y - x) * slope s w x y := by
  unfold response slope
  rw [add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  have h₁ : s i + x ≠ 0 := ne_of_gt (add_pos_of_pos_of_nonneg (hs i) hx)
  have h₂ : s i + y ≠ 0 := ne_of_gt (add_pos_of_pos_of_nonneg (hs i) hy)
  field_simp [h₁, h₂, ne_of_gt (hs i)]
  ring

/-- Every line has ratio (s+x)/(s+z). A lower spectral edge gives
a lower bound on the second slope. A nonzero finite spectrum gives a strict upper bound. -/
theorem held_slope (s w : ι → ℝ) (edge x y z : ℝ)
    (he : 0 < edge) (hs : ∀ i, edge ≤ s i)
    (hw : ∀ i, 0 ≤ w i) (signal : ∃ i, 0 < w i)
    (hx : 0 ≤ x) (hxy : x < y) (hyz : y < z) :
    (edge + x) / (edge + z) * slope s w x y ≤ slope s w y z ∧
    slope s w y z < slope s w x y := by
  have hz : 0 ≤ z := by linarith
  have hy : 0 ≤ y := by linarith
  have hxz : x < z := lt_trans hxy hyz
  have denom (i : ι) (t : ℝ) (ht : 0 ≤ t) : 0 < s i + t :=
    add_pos_of_pos_of_nonneg (lt_of_lt_of_le he (hs i)) ht
  have term (i : ι) : w i / ((s i + y) * (s i + z)) =
      (s i + x) / (s i + z) * (w i / ((s i + x) * (s i + y))) := by
    field_simp [ne_of_gt (denom i x hx), ne_of_gt (denom i y hy), ne_of_gt (denom i z hz)]
  constructor
  · unfold slope
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [term i]
    apply mul_le_mul_of_nonneg_right _ (div_nonneg (hw i) (mul_nonneg (denom i x hx).le (denom i y hy).le))
    apply (div_le_div_iff₀ (add_pos_of_pos_of_nonneg he hz) (denom i z hz)).mpr
    nlinarith [mul_nonneg (sub_nonneg.mpr (hs i)) (sub_nonneg.mpr hxz.le)]
  · unfold slope
    obtain ⟨j, hj⟩ := signal
    apply Finset.sum_lt_sum
    · intro i _
      rw [term i]
      exact mul_le_of_le_one_left
        (div_nonneg (hw i) (mul_nonneg (denom i x hx).le (denom i y hy).le))
        ((div_le_one (denom i z hz)).mpr (by linarith))
    · refine ⟨j, Finset.mem_univ j, ?_⟩
      rw [term j]
      exact mul_lt_of_lt_one_left
        (div_pos hj (mul_pos (denom j x hx) (denom j y hy)))
        ((div_lt_one (denom j z hz)).mpr (by linarith))

/-- Use the two measured readings and an independent lower edge to forecast the third. -/
theorem held_reading (s w : ι → ℝ) (offset edge x y z : ℝ)
    (he : 0 < edge) (hs : ∀ i, edge ≤ s i)
    (hw : ∀ i, 0 ≤ w i) (signal : ∃ i, 0 < w i)
    (hx : 0 ≤ x) (hxy : x < y) (hyz : y < z) :
    let D := response s w offset
    let early := (D y - D x) / (y - x)
    D y + (z - y) * (((edge + x) / (edge + z)) * early) ≤ D z ∧
    D z < D y + (z - y) * early := by
  dsimp only
  have pos (i : ι) : 0 < s i := lt_of_lt_of_le he (hs i)
  have hy : 0 ≤ y := by linarith
  have hz : 0 ≤ z := by linarith
  have early : (response s w offset y - response s w offset x) / (y - x) = slope s w x y := by
    apply (div_eq_iff (sub_ne_zero.mpr hxy.ne')).mpr
    rw [response_sub s w offset x y pos hx hy, mul_comm]
  have late := response_sub s w offset y z pos hy hz
  have bounds := held_slope s w edge x y z he hs hw signal hx hxy hyz
  rw [early]
  constructor
  · linarith [mul_le_mul_of_nonneg_left bounds.1 (sub_nonneg.mpr hyz.le)]
  · linarith [mul_lt_mul_of_pos_left bounds.2 (sub_pos.mpr hyz)]

end FiniteDispersion
