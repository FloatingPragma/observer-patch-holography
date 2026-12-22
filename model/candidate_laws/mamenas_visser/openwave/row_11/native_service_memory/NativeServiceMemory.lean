import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.NativeServiceMemory

open scoped InnerProductSpace

private theorem sorted_bound (a b c : ℝ) (ha : 0 ≤ a) (hab : a ≤ b)
    (hbc : b ≤ c) (hc : c ≤ 1) :
    (a - b)^2 + (a - c)^2 + (b - c)^2 ≤ 2 := by
  have hd : 0 ≤ c - a := by linarith
  have hs : 0 ≤ 1 - (c - a) := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hab) (sub_nonneg.mpr hbc),
    mul_nonneg hd hs, add_nonneg ha (sub_nonneg.mpr hc)]

/-- Centering three eigenvalues of an effect leaves squared length at most 2/3. -/
theorem centered_effect_squared (a b c : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (ha' : a ≤ 1) (hb' : b ≤ 1) (hc' : c ≤ 1) :
    (a - (a + b + c) / 3)^2 + (b - (a + b + c) / 3)^2 +
      (c - (a + b + c) / 3)^2 ≤ 2 / 3 := by
  rcases le_total a b with hab | hba
  · rcases le_total b c with hbc | hcb
    · nlinarith [sorted_bound a b c ha hab hbc hc']
    · rcases le_total a c with hac | hca
      · nlinarith [sorted_bound a c b ha hac hcb hb']
      · nlinarith [sorted_bound c a b hc hca hab hb']
  · rcases le_total a c with hac | hca
    · nlinarith [sorted_bound b a c hb hba hac hc']
    · rcases le_total b c with hbc | hcb
      · nlinarith [sorted_bound b c a hb hbc hca ha']
      · nlinarith [sorted_bound c b a hc hcb hba ha']

section Hilbert

variable {V : Type*} [NormedAddCommGroup V]

/-- A bound calibrated for one block applies to every independent repetition. -/
theorem iterate_contraction (block : V → V) (η : ℝ) (hη : 0 ≤ η)
    (calibrated : ∀ x, ‖block x‖ ≤ η * ‖x‖) (n : ℕ) (δ : V) :
    ‖block^[n] δ‖ ≤ η^n * ‖δ‖ := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply', pow_succ']
    exact (calibrated _).trans (by
      rw [mul_assoc]
      exact mul_le_mul_of_nonneg_left ih hη)

variable [InnerProductSpace ℝ V]

/-- The bound covers every centered detector effect on the receiving port.
    In the qutrit application the tag difference has norm √2 and the effect
    norm follows from centered_effect_squared and its spectrum. -/
theorem detector_gap (block : V → V) (η : ℝ) (hη : 0 ≤ η)
    (calibrated : ∀ x, ‖block x‖ ≤ η * ‖x‖) (n : ℕ) (δ effect : V)
    (tag : ‖δ‖ ≤ Real.sqrt 2) (meter : ‖effect‖ ≤ Real.sqrt (2 / 3)) :
    |⟪effect, block^[n] δ⟫_ℝ| ≤ Real.sqrt (2 / 3) * η^n * Real.sqrt 2 := by
  calc
    |⟪effect, block^[n] δ⟫_ℝ| ≤ ‖effect‖ * ‖block^[n] δ‖ :=
      abs_real_inner_le_norm _ _
    _ ≤ Real.sqrt (2 / 3) * (η^n * Real.sqrt 2) :=
      mul_le_mul meter ((iterate_contraction block η hη calibrated n δ).trans
        (mul_le_mul_of_nonneg_left tag (pow_nonneg hη _))) (norm_nonneg _)
        (Real.sqrt_nonneg _)
    _ = _ := by ring

/-- A receiver that has the service word can transport the measurement effect.
    Moving both arguments through the same isometry preserves the reading. -/
theorem retained_word (decode : V → V)
    (preserves : ∀ x y, ⟪decode x, decode y⟫_ℝ = ⟪x, y⟫_ℝ)
    (effect input : V) :
    ⟪decode effect, decode input⟫_ℝ = ⟪effect, input⟫_ℝ :=
  preserves _ _

end Hilbert

/-- With balanced label enrollment, one calibrated event bound controls
    every three-label decision rule, with or without an extra refusal result. -/
theorem balanced_guess (ε p00 p01 p02 p11 p22 : ℝ)
    (complete : p00 + p01 + p02 ≤ 1)
    (gap1 : |p11 - p01| ≤ ε) (gap2 : |p22 - p02| ≤ ε) :
    (p00 + p11 + p22) / 3 ≤ 1 / 3 + 2 * ε / 3 := by
  linarith [le_trans (le_abs_self (p11 - p01)) gap1,
    le_trans (le_abs_self (p22 - p02)) gap2]

end OPH.MamenasVisser.NativeServiceMemory
