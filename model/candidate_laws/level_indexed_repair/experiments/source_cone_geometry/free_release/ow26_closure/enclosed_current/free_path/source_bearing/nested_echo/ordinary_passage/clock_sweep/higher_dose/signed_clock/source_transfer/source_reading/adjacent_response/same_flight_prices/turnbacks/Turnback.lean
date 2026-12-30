import Mathlib

/-! Signed change of effective radial velocity at a recorded return to the same
station. Both ranges refer to one fixed work ruler; each observer calibration
can assign its own strictly positive traversal durations. -/

namespace OPH.ObserverRangeReturn

theorem velocity_change (a b t₁ t₂ : ℝ) :
    (a - b) / t₂ - (b - a) / t₁ = (a - b) * (t₂⁻¹ + t₁⁻¹) := by
  simp only [div_eq_mul_inv]
  ring

theorem farther_turn (a b t₁ t₂ : ℝ) (farther : a < b)
    (first : 0 < t₁) (second : 0 < t₂) :
    (a - b) / t₂ - (b - a) / t₁ < 0 := by
  rw [velocity_change]
  exact mul_neg_of_neg_of_pos (sub_neg.mpr farther)
    (add_pos (inv_pos.mpr second) (inv_pos.mpr first))

theorem nearer_turn (a b t₁ t₂ : ℝ) (nearer : b < a)
    (first : 0 < t₁) (second : 0 < t₂) :
    0 < (a - b) / t₂ - (b - a) / t₁ := by
  rw [velocity_change]
  exact mul_pos (sub_pos.mpr nearer)
    (add_pos (inv_pos.mpr second) (inv_pos.mpr first))

open scoped RealInnerProductSpace

/-- Given one compatible Euclidean interpretation of three purchased squared
ranges, recover the outward radial dot product of the full secant velocity
change from those three numbers and the two positive durations. -/
theorem return_vector_projection {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (a b : E) (t₁ t₂ : ℝ) :
    2 * ⟪b, t₂⁻¹ • (a - b) - t₁⁻¹ • (b - a)⟫ =
    (‖a‖^2 - ‖b‖^2 - ‖a-b‖^2) * (t₂⁻¹ + t₁⁻¹) := by
  simp only [inner_sub_right, real_inner_smul_right, real_inner_self_eq_norm_sq,
    norm_sub_sq_real, real_inner_comm b a]
  ring

theorem inward_vector_projection {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (a b : E) (t₁ t₂ : ℝ) (first : 0 < t₁) (second : 0 < t₂)
    (edges : ‖a‖^2 - ‖b‖^2 - ‖a-b‖^2 < 0) :
    ⟪b, t₂⁻¹ • (a - b) - t₁⁻¹ • (b - a)⟫ < 0 := by
  have h := mul_neg_of_neg_of_pos edges (add_pos (inv_pos.mpr second) (inv_pos.mpr first))
  rw [← return_vector_projection a b t₁ t₂] at h
  linarith

end OPH.ObserverRangeReturn
