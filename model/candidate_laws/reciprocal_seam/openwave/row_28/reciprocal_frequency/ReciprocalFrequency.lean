import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace OPH.ReciprocalFrequency
open Real Set

/-- The two radial Doppler factors may differ; an unknown common clock gain
also drops out of the two-way, two-range frequency comparison. -/
theorem two_range_gain_cancel (g c₁ c₂ d₁ d₂ : ℝ) (hg : g ≠ 0)
    (h₁ : c₁ ≠ 0) (h₂ : c₂ ≠ 0) (hd₁ : d₁ ≠ 0) (hd₂ : d₂ ≠ 0) :
    ((g*c₂*d₂)/(d₂/(g*c₂))) / ((g*c₁*d₁)/(d₁/(g*c₁))) = (c₂/c₁)^2 := by
  field_simp

/-- Two distinct radial radar half-times make the positive root of the
gain-free de Sitter prediction strictly increasing even when one arm is zero. -/
theorem response_increases {a b : ℝ} (ha : 0 ≤ a) (hab : a < b) :
    StrictMonoOn (fun h => cosh (b*h) / cosh (a*h)) (Ici 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ici _)
  · exact ((continuous_cosh.comp (continuous_const.mul continuous_id)).div
      (continuous_cosh.comp (continuous_const.mul continuous_id))
      (fun h => (cosh_pos (a*h)).ne')).continuousOn
  intro x hx
  rw [interior_Ici, mem_Ioi] at hx
  have db := ((hasDerivAt_const_mul b (x := x)).cosh)
  have da := ((hasDerivAt_const_mul a (x := x)).cosh)
  change 0 < deriv ((fun h : ℝ => cosh (b*h)) / (fun h : ℝ => cosh (a*h))) x
  rw [(db.div da (cosh_pos (a*x)).ne').deriv]
  apply div_pos _ (sq_pos_of_pos (cosh_pos _))
  have hbx := mul_pos (ha.trans_lt hab) hx
  have hdiff : 0 < b*x-a*x := sub_pos.mpr (mul_lt_mul_of_pos_right hab hx)
  have hp := mul_pos (mul_pos (sub_pos.mpr hab) (sinh_pos_iff.mpr hbx)) (cosh_pos (a*x))
  have hq := mul_nonneg ha (sinh_pos_iff.mpr hdiff).le
  rw [sinh_sub] at hq
  nlinarith

end OPH.ReciprocalFrequency
