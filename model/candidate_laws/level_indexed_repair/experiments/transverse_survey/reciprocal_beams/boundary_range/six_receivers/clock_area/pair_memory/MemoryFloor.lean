import Mathlib.Analysis.SpecialFunctions.Artanh
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace OPH.PairMemory

/-- Sum over the finite terminal paths of a fixed reader. Each independent source
renewal contributes (1 + parity*t)/16. Its denominator and any private fixed
randomization are included in w. For early stopping set unused factors to one. -/
theorem three_clearing_mean {Ω : Type*} [Fintype Ω] (w x y z : Ω → ℝ) :
    ∃ a b c d : ℝ, ∀ t : ℝ,
      (∑ i, w i * (1+x i*t) * (1+y i*t) * (1+z i*t)) =
      a+b*t+c*t^2+d*t^3 := by
  refine ⟨∑ i, w i, ∑ i, w i*(x i+y i+z i),
    ∑ i, w i*(x i*y i+x i*z i+y i*z i), ∑ i, w i*x i*y i*z i, ?_⟩
  intro t
  simp only [Finset.sum_mul, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem cubic_slope (a b c d t : ℝ) :
    HasDerivAt (fun u : ℝ => a+b*u+c*u^2+d*u^3) (b+2*c*t+3*d*t^2) t := by
  convert ((((hasDerivAt_const t a).add ((hasDerivAt_id' t).const_mul b)).add
    (((hasDerivAt_id' t).fun_pow 2).const_mul c)).add
    (((hasDerivAt_id' t).fun_pow 3).const_mul d)) using 1
  ring

private theorem four_targets :
    Real.artanh (1/2) = Real.log 3 / 2 ∧ Real.artanh (-(1/2)) = -Real.log 3 / 2 ∧
    Real.artanh (3/4) = Real.log 7 / 2 ∧ Real.artanh (-(3/4)) = -Real.log 7 / 2 := by
  repeat' constructor
  all_goals rw [Real.artanh_eq_half_log (by constructor <;> norm_num)]
  all_goals (norm_num [Real.log_div]; ring)

private theorem log_gap : Real.log (49/27) = 2*Real.log 7 - 3*Real.log 3 := by
  rw [show (49/27:ℝ) = 7^2/3^3 by norm_num, Real.log_div (by norm_num) (by norm_num),
    Real.log_pow, Real.log_pow]
  norm_num

/-- No fixed quadratic slope approximates -artanh on all four settings more
accurately. The four signed residuals cancel the three adjustable coefficients. -/
theorem four_setting_error (a b c ε : ℝ)
    (bound : ∀ t ∈ ({1/2, -(1/2), 3/4, -(3/4)} : Set ℝ),
      |a+b*t+c*t^2+Real.artanh t| ≤ ε) :
    Real.log (49/27) / 10 ≤ ε := by
  obtain ⟨hp, hm, kp, km⟩ := four_targets
  have h₁ := (abs_le.mp (bound (1/2) (by simp))).1
  have h₂ := (abs_le.mp (bound (-(1/2)) (by simp))).2
  have h₃ := (abs_le.mp (bound (3/4) (by simp))).2
  have h₄ := (abs_le.mp (bound (-(3/4)) (by simp))).1
  rw [hp] at h₁
  rw [hm] at h₂
  rw [kp] at h₃
  rw [km] at h₄
  rw [log_gap]
  linarith only [h₁, h₂, h₃, h₄]

/-- A linear slope attains the error floor, with alternating signed errors. -/
theorem linear_witness (t : ℝ) (ht : t ∈ ({1/2, -(1/2), 3/4, -(3/4)} : Set ℝ)) :
    |-(2/5)*(Real.log 3+Real.log 7)*t+Real.artanh t| = Real.log (49/27)/10 := by
  have hn : 0 ≤ Real.log (49/27) := Real.log_nonneg (by norm_num)
  obtain ⟨hp, hm, kp, km⟩ := four_targets
  rcases ht with h | h | h | h
  all_goals subst t
  all_goals first | rw [hp] | rw [hm] | rw [kp] | rw [km]
  all_goals apply (abs_eq (by linarith : 0 ≤ Real.log (49/27)/10)).mpr
  all_goals rw [log_gap]
  · right; ring
  · left; ring
  · left; ring
  · right; ring

end OPH.PairMemory
