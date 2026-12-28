import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Two finite implications used by the optical aperture comparison. -/
namespace OPH.ProfileReading

/-- Multiply disc-mean minus annular density by πb²/m, with c = sqrt(1-(b/R)²). -/
theorem shell_shear_sign_identity (c : ℝ) (hc : c ≠ 0) :
    (1-c) - (1-c^2)/(2*c) = -(1-c)^2/(2*c) := by
  field_simp
  ring

/-- Covariance entry on the equally weighted diagonal pair minus that on
the equally weighted off-diagonal pair, about their common mean. -/
theorem covariance_difference_entry (p q r s : ℝ) :
    ((p+r)*(q+s) - (p-r)*(q-s))/4 = (p*s+r*q)/2 := by ring

/-- Two different aperture ratios exclude cancellation by one pair of mass scales. -/
theorem unequal_ratio_forces_signal (m n a b c d : ℝ) (hm : m ≠ 0)
    (h : a * d ≠ b * c) : ¬ (m * a = n * c ∧ m * b = n * d) := by
  rintro ⟨h₁, h₂⟩
  have hz : m * (a * d - b * c) = 0 := by
    linear_combination d * h₁ - c * h₂
  exact h (sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left hm))

/-- Two switches with matched fair marginals can change the two-aperture
covariance whenever each switch has a nonzero two-dimensional response. -/
theorem repooling_changes_covariance (u v p q : ℝ)
    (hu : 0 < u ^ 2 + v ^ 2) (hp : 0 < p ^ 2 + q ^ 2) :
    ¬ (u * p = 0 ∧ u * q + v * p = 0 ∧ v * q = 0) := by
  rintro ⟨h₁,h₂,h₃⟩
  have hid : (u*p)^2 + (v*q)^2 + (u*q+v*p)^2 =
      (u^2+v^2)*(p^2+q^2) + 2*(u*p)*(v*q) := by ring
  rw [h₁, h₂, h₃] at hid
  nlinarith [mul_pos hu hp]

end OPH.ProfileReading
