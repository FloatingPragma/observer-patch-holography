import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith

open scoped InnerProductSpace

namespace OPH.FreeReturn

/-- The sum of squared diagonal lengths cannot exceed that of the four sides,
in any real inner-product range reconstruction. -/
theorem diagonal_bound {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (a b c d : E) :
    dist a c ^ 2 + dist b d ^ 2 ≤
      dist a b ^ 2 + dist b c ^ 2 + dist c d ^ 2 + dist d a ^ 2 := by
  have h : 0 ≤ ‖(a+c)-(b+d)‖^2 := sq_nonneg _
  simp only [dist_eq_norm, ← real_inner_self_eq_norm_sq, inner_sub_left,
    inner_sub_right, inner_add_left, inner_add_right, real_inner_comm b a,
    real_inner_comm c a, real_inner_comm d a, real_inner_comm c b,
    real_inner_comm d b, real_inner_comm d c] at h ⊢
  linarith

/-- Necessary relative error in the observed six-length test, after
factoring out the shared positive scale. -/
theorem distortion_floor (e : ℝ) (small : e ≤ 1) (pos : 0 ≤ e)
    (fit : 20*(1-e)^2 ≤ 16*(1+e)^2) :
    (Real.sqrt 5-2)/(Real.sqrt 5+2) ≤ e := by
  have hs := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5)
  have hpos := Real.sqrt_nonneg 5
  have a : 0 ≤ Real.sqrt 5 * (1-e) := mul_nonneg hpos (by linarith)
  have b : 0 ≤ 2*(1+e) := by linarith
  have hsq : (Real.sqrt 5 * (1-e))^2 ≤ (2*(1+e))^2 := by
    rw [mul_pow,hs]; nlinarith
  have hle : Real.sqrt 5 * (1-e) ≤ 2*(1+e) := by nlinarith only [hsq,a,b]
  apply (div_le_iff₀ (by linarith : 0 < Real.sqrt 5+2)).2
  linarith

end OPH.FreeReturn
