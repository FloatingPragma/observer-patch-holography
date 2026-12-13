import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/- The analytic input is the squared-norm ramp estimate for the conserved
   residual. This file checks its scalar consequences with rational margins. -/

namespace ReciprocalSeam.ContinuousRepair

def Ramp (p : ℕ → ℝ) (r n : ℕ) : Prop :=
  ∃ z : ℝ, p n ≤ z^2 ∧ 0 ≤ z ∧
    (((r : ℝ)+1)/108 - 4431/10000)*z^2 ≤
      1835/100000*z + 15708/10000*p r / ((n : ℝ)-r)^2

lemma step (a b c t z : ℝ) (h : a*z^2 ≤ b*z+c)
    (ha : 0 < a) (hz : 0 ≤ z) (ht : 0 ≤ t)
    (up : b ≤ a*t) (strict : b*t+c < a*t^2) : z^2 ≤ t^2 := by
  by_contra! hn
  have hzt : t < z := by nlinarith
  have hs := mul_nonneg (sub_nonneg.mpr up) (sub_nonneg.mpr hzt.le)
  have he := mul_nonneg ha.le (sq_nonneg (z-t))
  have hf := mul_nonneg (mul_nonneg ha.le ht) (sub_nonneg.mpr hzt.le)
  nlinarith only [hs,he,hf,strict,h]

lemma ramp_step (p : ℕ → ℝ) (r n : ℕ) (b t : ℝ)
    (prev : p r ≤ b) (hr : Ramp p r n)
    (ha : 0 < ((r : ℝ)+1)/108 - 4431/10000) (ht : 0 ≤ t)
    (up : 1835/100000 ≤ (((r : ℝ)+1)/108 - 4431/10000)*t)
    (strict : 1835/100000*t + 15708/10000*b / ((n : ℝ)-r)^2 <
       (((r : ℝ)+1)/108 - 4431/10000)*t^2) : p n ≤ t^2 := by
  obtain ⟨z, hp, hz, h⟩ := hr
  have bound := div_le_div_of_nonneg_right
    (mul_le_mul_of_nonneg_left prev (by norm_num : (0:ℝ) ≤ 15708/10000))
    (sq_nonneg ((n : ℝ)-r))
  exact hp.trans (step _ _ _ _ _ (h.trans (add_le_add_right bound _)) ha hz ht up strict)

theorem quartet_retention (p : ℕ → ℝ) (start : p 55 ≤ 1)
    (a : Ramp p 55 64) (b : Ramp p 64 72) (c : Ramp p 72 79)
    (d : Ramp p 79 86) (e : Ramp p 86 93) :
    996/1000 < 1 - p 93 := by
  have h₁ := ramp_step p 55 64 _ (6432/10000) start a (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  have h₂ := ramp_step p 64 72 _ (3173/10000) h₁ b (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  have h₃ := ramp_step p 72 79 _ (1636/10000) h₂ c (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  have h₄ := ramp_step p 79 86 _ (928/10000) h₃ d (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  have h₅ := ramp_step p 86 93 _ (628/10000) h₄ e (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  linarith

end ReciprocalSeam.ContinuousRepair
