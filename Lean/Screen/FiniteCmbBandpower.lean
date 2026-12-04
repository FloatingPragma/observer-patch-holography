import Mathlib

/-!
# Which finite CMB bandpowers do the measured rows determine?

The input coordinates are independent source-bin powers on a declared finite
model. Each measured covariance summary and each calibrated detector bandpower
is a linear form in those powers. A target may be determined even when the
whole source spectrum is not. Strictly positive spectra suffice to witness
failure. The error theorem treats both readout errors and imperfect row span.

This file does not supply a native source, physical time and metric, a
polarized transport law, or the detector calibration.
-/

set_option autoImplicit false

namespace OPH.FiniteCmbBandpower

open scoped BigOperators

variable {I J : Type*}

/-- The target agrees whenever all measured rows agree on two strictly
positive spectra. Amplitude and normalization are not fixed. -/
def DeterminesOnPositive (rows : J → (I → ℝ) →ₗ[ℝ] ℝ)
    (target : (I → ℝ) →ₗ[ℝ] ℝ) : Prop :=
  ∀ p q, (∀ i, 0 < p i) → (∀ i, 0 < q i) →
    (∀ j, rows j p = rows j q) → target p = target q

/-- Every invisible direction is a difference of strictly positive spectra.
The positive and negative parts produce the explicit indistinguishable pair. -/
theorem positive_spectra_hide_direction
    (rows : J → (I → ℝ) →ₗ[ℝ] ℝ) (target : (I → ℝ) →ₗ[ℝ] ℝ)
    (v : I → ℝ) (hv : ∀ j, rows j v = 0) :
    ∃ p q, (∀ i, 0 < p i) ∧ (∀ i, 0 < q i) ∧
      (∀ j, rows j p = rows j q) ∧ target p - target q = target v := by
  let p : I → ℝ := fun i => 1 + max (v i) 0
  let q : I → ℝ := fun i => 1 + max (-v i) 0
  have hd : p - q = v := by
    funext i
    change (1 + max (v i) 0) - (1 + max (-v i) 0) = v i
    rcases le_total 0 (v i) with hi | hi
    · rw [max_eq_left hi, max_eq_right (by linarith : -v i ≤ 0)]
      ring
    · rw [max_eq_right hi, max_eq_left (by linarith : 0 ≤ -v i)]
      ring
  refine ⟨p, q, fun i => ?_, fun i => ?_, fun j => ?_, ?_⟩
  · change 0 < 1 + max (v i) 0
    linarith [le_max_right (v i) 0]
  · change 0 < 1 + max (-v i) 0
    linarith [le_max_right (-v i) 0]
  · exact sub_eq_zero.mp (by rw [← map_sub, hd, hv])
  · rw [← map_sub, hd]

variable [Fintype J]

/-- Identifying a particular bandpower takes exactly a row-span certificate.
All assumptions of the finite source and detector model remain explicit. -/
theorem determines_iff_row_certificate
    (rows : J → (I → ℝ) →ₗ[ℝ] ℝ) (target : (I → ℝ) →ₗ[ℝ] ℝ) :
    DeterminesOnPositive rows target ↔
      ∃ c : J → ℝ, ∀ p, target p = ∑ j, c j * rows j p := by
  constructor
  · intro ht
    have hk : (⨅ j, LinearMap.ker (rows j)) ≤ LinearMap.ker target := by
      intro v hv
      have hzero : ∀ j, rows j v = 0 := by
        simpa only [Submodule.mem_iInf, LinearMap.mem_ker] using hv
      obtain ⟨p, q, hp, hq, hm, hd⟩ := positive_spectra_hide_direction rows target v hzero
      rw [ht p q hp hq hm, sub_self] at hd
      exact LinearMap.mem_ker.mpr hd.symm
    have hs := mem_span_of_iInf_ker_le_ker hk
    obtain ⟨c, hc⟩ := (Submodule.mem_span_range_iff_exists_fun ℝ).mp hs
    refine ⟨c, fun p => ?_⟩
    simpa only [LinearMap.coe_sum, Finset.sum_apply, LinearMap.smul_apply, smul_eq_mul]
      using (LinearMap.congr_fun hc p).symm
  · rintro ⟨c, hc⟩ p q _ _ hread
    simp only [hc, hread]

variable [Fintype I]

/-- Deterministic error budget in a diagonal finite source model. `r` is the
remaining unrepresented response coefficient on each source bin. The weight
`p` is nonnegative, `δ` bounds each residual and `M` bounds total source power.
Measured `y` need not be an exactly realizable readout tuple. -/
theorem target_error_budget
    (p r : I → ℝ) (c exact y ε : J → ℝ) (δ M target : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hr : ∀ i, |r i| ≤ δ)
    (hδ : 0 ≤ δ) (hM : ∑ i, p i ≤ M) (hy : ∀ j, |exact j - y j| ≤ ε j)
    (ht : target = (∑ j, c j * exact j) + ∑ i, r i * p i) :
    |target - ∑ j, c j * y j| ≤ (∑ j, |c j| * ε j) + δ * M := by
  have he : target - ∑ j, c j * y j =
      (∑ j, c j * (exact j - y j)) + ∑ i, r i * p i := by
    rw [ht]
    simp only [mul_sub, Finset.sum_sub_distrib]
    ring
  rw [he]
  calc
    _ ≤ |∑ j, c j * (exact j - y j)| + |∑ i, r i * p i| := abs_add_le _ _
    _ ≤ (∑ j, |c j * (exact j - y j)|) + ∑ i, |r i * p i| :=
      add_le_add (Finset.abs_sum_le_sum_abs _ _) (Finset.abs_sum_le_sum_abs _ _)
    _ ≤ (∑ j, |c j| * ε j) + ∑ i, δ * p i := by
      apply add_le_add <;> apply Finset.sum_le_sum <;> intro k _
      · rw [abs_mul]
        exact mul_le_mul_of_nonneg_left (hy k) (abs_nonneg _)
      · rw [abs_mul, abs_of_nonneg (hp k)]
        exact mul_le_mul_of_nonneg_right (hr k) (hp k)
    _ ≤ _ := by
      rw [← Finset.mul_sum]
      exact add_le_add_right (mul_le_mul_of_nonneg_left hM hδ) _

#print axioms positive_spectra_hide_direction
#print axioms determines_iff_row_certificate
#print axioms target_error_budget

end OPH.FiniteCmbBandpower
