import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! A visibility floor from a pair of quadratures with an unknown
    common phase, and the conditioning of a local quadratic witness. -/
namespace ReciprocalSeam.OW04.Discharge

theorem two_settings {x y angle t θ G loss : ℝ}
    (phase₁ : x = Real.exp (-(t*θ)) * Real.cos angle)
    (phase₂ : y = Real.exp (-(t*θ)) * Real.sin angle)
    (slope : 5468/100000 ≤ t) (gain : 0 < θ)
    (first : (9946/10000 : ℝ)^2 ≤ x^2+y^2)
    (weight : G ≤ θ * (614/1000)) (later : loss ≤ 2*G) :
    θ < 1/10 ∧ 94048/100000 < (1 + Real.exp (-loss))/2 := by
  have he : x^2+y^2 = (Real.exp (-(t*θ)))^2 := by
    rw [phase₁, phase₂, mul_pow, mul_pow, ← mul_add, Real.cos_sq_add_sin_sq, mul_one]
  rw [he] at first
  have amp : 9946/10000 ≤ Real.exp (-(t*θ)) := by
    nlinarith [Real.exp_pos (-(t*θ))]
  have cmp := mul_le_mul_of_nonneg_right amp (Real.exp_pos (t*θ)).le
  rw [Real.exp_neg, inv_mul_cancel₀ (Real.exp_pos (t*θ)).ne'] at cmp
  have ub : θ < 1/10 := by
    nlinarith [Real.add_one_le_exp (t*θ),mul_le_mul_of_nonneg_right slope gain.le]
  have floor : 1 - 614/10000 < Real.exp (-loss/2) := by
    linarith [Real.add_one_le_exp (-loss/2)]
  have eq : Real.exp (-loss) = (Real.exp (-loss/2))^2 := by
    rw [pow_two, ← Real.exp_add]
    congr 1
    ring
  rw [eq]
  constructor
  · exact ub
  · nlinarith

theorem detector {w l : ℝ}
    (trace_error : l - 18921/1000000 ≤
      21/1000000 + (1/100000000 + 2*262144*21/10^12)*26*(2*l+1/2))
    (witness_error : 14213/1000000 - w ≤
      67/1000000 + (1/100000000 + 2*262144*67/10^12)*26*(2*l+1/2)) :
    13654/1000000 < w := by
  linarith
end ReciprocalSeam.OW04.Discharge
