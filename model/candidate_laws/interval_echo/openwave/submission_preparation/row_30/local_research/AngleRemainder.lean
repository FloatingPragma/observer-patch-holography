import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic

namespace OpenWave.PrismAngle

open Real Set

private theorem from_zero (f g : ℝ → ℝ) (df : ∀ x, HasDerivAt f (g x) x)
    (start : f 0 = 0) (slope : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ g x)
    {x : ℝ} (hx : x ∈ Icc (0 : ℝ) 1) : 0 ≤ f x := by
  have hc : Continuous f := continuous_iff_continuousAt.mpr (fun x ↦ (df x).continuousAt)
  have hm : MonotoneOn f (Icc (0 : ℝ) 1) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _) hc.continuousOn
      (fun t _ ↦ (df t).hasDerivWithinAt) (fun t ht ↦ slope t (interior_subset ht))
  simpa [start] using hm (show (0 : ℝ) ∈ Icc 0 1 by constructor <;> norm_num) hx hx.1

private theorem numerator_deriv (x : ℝ) :
    HasDerivAt (fun y ↦ sin y - y * cos y) (x * sin x) x := by
  convert (hasDerivAt_sin x).sub ((hasDerivAt_id x).mul (hasDerivAt_cos x)) using 1
  simp

private theorem sine_lower {d : ℝ} (hx : d ∈ Icc (0 : ℝ) 1) :
    0 ≤ sin d - d + d ^ 3 / 6 := by
  apply from_zero (fun x ↦ sin x - x + x ^ 3 / 6) (fun x ↦ cos x - 1 + x ^ 2 / 2) _ _ _ hx
  · intro x
    convert ((hasDerivAt_sin x).sub (hasDerivAt_id x)).add
      (((hasDerivAt_id x).pow 3).div_const 6) using 1
    simp
    ring
  · simp
  · intro x _
    linarith [one_sub_sq_div_two_le_cos (x := x)]

/-- Both endpoints of the signed detuning correction in the finite comparison.
They are independent of the measured frequency and wave number. -/
theorem cotangent_remainder {d : ℝ} (hd : 0 < d) (hd₁ : d ≤ 1) :
    d ^ 2 / 3 - d ^ 4 / 30 ≤ 1 - d * cos d / sin d ∧
    1 - d * cos d / sin d ≤ d ^ 2 / (3 * (1 - d ^ 2 / 6)) := by
  have hx : d ∈ Icc (0 : ℝ) 1 := ⟨hd.le, hd₁⟩
  have top := from_zero (fun x ↦ x ^ 3 / 3 - (sin x - x * cos x))
      (fun x ↦ x * (x - sin x)) (fun x ↦ by
        convert (((hasDerivAt_id x).pow 3).div_const 3).sub (numerator_deriv x) using 1
        simp
        ring)
      (by simp) (fun x h ↦ mul_nonneg h.1 (sub_nonneg.mpr (sin_le h.1))) hx
  have bottom := sine_lower hx
  have floor := from_zero (fun x ↦ sin x - x * cos x - (x ^ 3 / 3 - x ^ 5 / 30))
      (fun x ↦ x * (sin x - x + x^3 / 6)) (fun x ↦ by
        convert (numerator_deriv x).sub ((((hasDerivAt_id x).pow 3).div_const 3).sub
          (((hasDerivAt_id x).pow 5).div_const 30)) using 1
        simp
        ring)
      (by simp) (fun x h ↦ mul_nonneg h.1 (sine_lower h)) hx
  have st : 0 < sin d := sin_pos_of_pos_of_lt_pi hd (by linarith [pi_gt_three])
  have dsq : d^2 ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr hd₁) (by linarith : 0 ≤ 1+d)]
  have ht : 0 < 1 - d ^ 2 / 6 := by linarith
  change 0 ≤ d ^ 3 / 3 - (sin d - d * cos d) at top
  change 0 ≤ sin d - d * cos d - (d ^ 3 / 3 - d ^ 5 / 30) at floor
  rw [show 1 - d * cos d / sin d = (sin d - d * cos d) / sin d by field_simp]
  constructor
  · apply (le_div_iff₀ st).mpr
    have hn : 0 ≤ d^2 / 3 - d^4 / 30 := by
      nlinarith [mul_nonneg (sq_nonneg d) (sub_nonneg.mpr dsq)]
    calc
      _ ≤ (d^2/3 - d^4/30) * d := mul_le_mul_of_nonneg_left (sin_le hd.le) hn
      _ ≤ _ := by linarith
  · calc
      _ ≤ (d ^ 3 / 3) / (d * (1 - d ^ 2 / 6)) :=
        div_le_div₀ (by positivity) (by linarith) (mul_pos hd ht) (by nlinarith)
      _ = _ := by field_simp

end OpenWave.PrismAngle
