import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-! Compare the mechanical speed and kinetic increment of one candidate
on a positive relativistic shell. There is no phase-to-momentum ruler. -/

namespace ReciprocalSeam.Velocity

/-- Eliminate momentum from E² = R² + c²p² and E v = c² p. -/
theorem balance (R K c p v : ℝ) (shell : (R+K)^2 = R^2 + c^2*p^2)
    (motion : (R+K)*v = c^2*p) :
    (c^2-v^2)*(R+K)^2 = c^2*R^2 := by
  have h := congrArg (fun x : ℝ => x^2) motion
  dsimp at h
  linear_combination c^2 * shell - h

/-- Any two observations on the same shell in one speed calibration
preserve the order of positive kinetic gains in squared speed. -/
theorem speed_order (R c k l v w : ℝ) (hr : 0 ≤ R)
    (hk : 0 < k) (hkl : k < l)
    (first : (c^2-v^2)*(R+k)^2 = c^2*R^2)
    (second : (c^2-w^2)*(R+l)^2 = c^2*R^2) :
    v^2 ≤ w^2 := by
  have h₀ : 0 < (R+k)^2 := pow_pos (add_pos_of_nonneg_of_pos hr hk) 2
  have h₁ : (R+k)^2 ≤ (R+l)^2 := by
    nlinarith [mul_nonneg hr (sub_nonneg.mpr hkl.le)]
  have h₂ : 0 ≤ c^2-v^2 := by
    by_contra! h
    exact (not_lt.mpr (mul_nonneg (sq_nonneg c) (sq_nonneg R)))
      (first ▸ mul_neg_of_neg_of_pos h h₀)
  have h₃ := mul_le_mul_of_nonneg_left h₁ h₂
  rw [first, ← second] at h₃
  have h₄ := le_of_mul_le_mul_right h₃ (lt_of_lt_of_le h₀ h₁)
  linarith

end ReciprocalSeam.Velocity
