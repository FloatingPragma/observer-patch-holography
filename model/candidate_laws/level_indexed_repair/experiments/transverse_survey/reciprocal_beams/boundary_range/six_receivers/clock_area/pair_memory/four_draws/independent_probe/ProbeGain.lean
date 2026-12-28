import Mathlib.Analysis.SpecialFunctions.Artanh
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace OPH.FourSourceProbe

abbrev Settings : Set ℝ := {1/2, -(1/2), 3/4, -(3/4)}

-- This is the derivative of any quartic with leading coefficient q.
def Within (a b c q ε : ℝ) : Prop :=
  ∀ t ∈ Settings, |a+b*t+c*t^2+4*q*t^3+Real.artanh t| ≤ ε

private theorem targets :
    Real.artanh (1/2) = Real.log 3 / 2 ∧ Real.artanh (-(1/2)) = -Real.log 3 / 2 ∧
    Real.artanh (3/4) = Real.log 7 / 2 ∧ Real.artanh (-(3/4)) = -Real.log 7 / 2 := by
  repeat' constructor
  all_goals rw [Real.artanh_eq_half_log (by constructor <;> norm_num)]
  all_goals (norm_num [Real.log_div]; ring)

private theorem gap : Real.log (49/27) = 2*Real.log 7 - 3*Real.log 3 := by
  rw [show (49/27:ℝ) = 7^2/3^3 by norm_num, Real.log_div (by norm_num) (by norm_num),
    Real.log_pow, Real.log_pow]
  norm_num

/-- Four opposite settings isolate the quartic response even if the other
three slope coefficients are different on each opening. -/
theorem required_fourth {a b c q ε : ℝ} (h : Within a b c q ε) :
    |3*q/8 + Real.log (49/27)/10| ≤ ε := by
  obtain ⟨hp, hm, kp, km⟩ := targets
  have h₁ := abs_le.mp (h (1/2) (by simp [Settings]))
  have h₂ := abs_le.mp (h (-(1/2)) (by simp [Settings]))
  have h₃ := abs_le.mp (h (3/4) (by simp [Settings]))
  have h₄ := abs_le.mp (h (-(3/4)) (by simp [Settings]))
  rw [hp] at h₁
  rw [hm] at h₂
  rw [kp] at h₃
  rw [km] at h₄
  rw [gap, abs_le]
  constructor <;> linarith only [h₁.1, h₁.2, h₂.1, h₂.2, h₃.1, h₃.2, h₄.1, h₄.2]

/-- The measured fractions are the two registered target-return coefficients.
A common gain may even be negative. Lower-degree corrections are independent. -/
theorem two_opening_gain (a b c d e f gain ε : ℝ)
    (h₂ : Within a b c (3*gain/8) ε)
    (h₃ : Within d e f (7*gain/8) ε) :
    Real.log (49/27)/25 ≤ ε := by
  have u := abs_le.mp (required_fourth h₂)
  have v := abs_le.mp (required_fourth h₃)
  linarith only [u.2, v.1]

end OPH.FourSourceProbe
