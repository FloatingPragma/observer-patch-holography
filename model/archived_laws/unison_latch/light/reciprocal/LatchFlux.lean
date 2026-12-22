import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Finite lower bounds from directional readings

Use one finite grid and normalized nonnegative weights. A label may be
a pair (time, direction). The last theorem uses a single budget ρ at each
grid site for the sum over these labels, so multiple components cannot
each spend the whole budget. Calibration, the measured correlation and
the area response are hypotheses. No continuum or statistical inference
is used.
-/

namespace UnisonLatch.Flux

variable {I J : Type*}

/-- One component on a weighted grid. -/
theorem weighted_energy (s : Finset I) (w x ρ : I → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (normalized : ∑ i ∈ s, w i = 1)
    (density : ∀ i ∈ s, x i ^ 2 / 2 ≤ ρ i) :
    (∑ i ∈ s, w i * x i) ^ 2 / 2 ≤ ∑ i ∈ s, w i * ρ i := by
  have h := Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul s
    (r := fun i => w i * x i) (g := fun i => w i * x i ^ 2) hw
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) (fun i _ => by ring)
  rw [normalized, one_mul] at h
  have k : (∑ i ∈ s, w i * x i ^ 2) ≤ ∑ i ∈ s, 2 * (w i * ρ i) := by
    apply Finset.sum_le_sum
    intro i hi
    linarith [mul_le_mul_of_nonneg_left (density i hi) (hw i hi)]
  rw [← Finset.mul_sum] at k
  linarith

/-- The estimate holds for any fixed finite readings and templates.
How a lower bound b was obtained is outside this implication. -/
theorem template_bound (t : Finset J) (p f : J → ℝ) {b : ℝ}
    (positive : 0 < b) (signal : b ≤ ∑ j ∈ t, p j * f j)
    (power : 0 < ∑ j ∈ t, p j ^ 2) :
    b ^ 2 / (∑ j ∈ t, p j ^ 2) ≤ ∑ j ∈ t, f j ^ 2 := by
  apply (div_le_iff₀ power).mpr
  rw [mul_comm]
  exact ((sq_le_sq₀ positive.le (positive.le.trans signal)).mpr signal).trans
    (Finset.sum_mul_sq_le_sq_mul_sq t p f)

/-- The factor 1/3 follows from the supplied component scale √(2/3)
and the quadratic cost 1/2. -/
theorem calibrated_energy (s : Finset I) (t : Finset J)
    (w ρ : I → ℝ) (x : J → I → ℝ) (f : J → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (normalized : ∑ i ∈ s, w i = 1)
    (density : ∀ i ∈ s, (∑ j ∈ t, x j i ^ 2 / 2) ≤ ρ i)
    (calibration : ∀ j ∈ t, (∑ i ∈ s, w i * x j i) = Real.sqrt (2/3) * f j) :
    (∑ j ∈ t, f j ^ 2) / 3 ≤ ∑ i ∈ s, w i * ρ i := by
  calc
    _ = ∑ j ∈ t, f j ^ 2 / 3 := by simp only [div_eq_mul_inv, Finset.sum_mul]
    _ ≤ ∑ j ∈ t, ∑ i ∈ s, w i * (x j i ^ 2 / 2) := by
      apply Finset.sum_le_sum
      intro j hj
      have h := weighted_energy s w (x j) (fun i => x j i ^ 2 / 2)
        hw normalized (fun _ _ => le_rfl)
      rw [calibration j hj, mul_pow, Real.sq_sqrt (by norm_num)] at h
      linarith
    _ ≤ _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_le_sum
      intro i hi
      rw [← Finset.mul_sum]
      exact mul_le_mul_of_nonneg_left (density i hi) (hw i hi)

/-- Conditional total deficit for a specified comparison. -/
theorem area_deficit (s : Finset I) (t : Finset J)
    (w ρ : I → ℝ) (x : J → I → ℝ) (p f : J → ℝ) {g C b D : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (normalized : ∑ i ∈ s, w i = 1)
    (density : ∀ i ∈ s, (∑ j ∈ t, x j i ^ 2 / 2) ≤ ρ i)
    (calibration : ∀ j ∈ t, (∑ i ∈ s, w i * x j i) = Real.sqrt (2/3) * f j)
    (positive : 0 < b) (signal : b ≤ ∑ j ∈ t, p j * f j)
    (power : 0 < ∑ j ∈ t, p j ^ 2) (gain : 0 ≤ g * C)
    (response : g * C * (∑ i ∈ s, w i * ρ i) ≤ D) :
    g * C / 3 * (b ^ 2 / (∑ j ∈ t, p j ^ 2)) ≤ D := by
  have h := template_bound t p f positive signal power
  have k := calibrated_energy s t w ρ x f hw normalized density calibration
  calc
    _ = g * C * ((b ^ 2 / (∑ j ∈ t, p j ^ 2)) / 3) := by ring
    _ ≤ _ := (mul_le_mul_of_nonneg_left
      ((div_le_div_of_nonneg_right h (by norm_num : (0 : ℝ) ≤ 3)).trans k) gain).trans response

assert_no_sorry weighted_energy
assert_no_sorry template_bound
assert_no_sorry calibrated_energy
assert_no_sorry area_deficit

end UnisonLatch.Flux
