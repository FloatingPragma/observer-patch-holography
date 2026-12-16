import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four timing marks give two scaled odd differences. The profile
derivatives, their common amplitude coefficient and the response model
are inputs. The algebra permits either sign of the determinant. -/

namespace ReciprocalSeam.WickFront

variable {a T d₁ d₂ e₁ e₂ y₁ y₂ ε₁ ε₂ b₁ b₂ : ℝ}

/-- Eliminate the nuisance coefficient a at the two offsets. -/
theorem contrast (first : y₁ = a*d₁ - T*e₁ + ε₁)
    (second : y₂ = a*d₂ - T*e₂ + ε₂) :
    d₂*y₁ - d₁*y₂ = (d₁*e₂ - d₂*e₁)*T + d₂*ε₁ - d₁*ε₂ := by
  rw [first, second]
  ring

theorem recover (first : y₁ = a*d₁ - T*e₁) (second : y₂ = a*d₂ - T*e₂)
    (rank : d₁*e₂ - d₂*e₁ ≠ 0) :
    (d₂*y₁ - d₁*y₂) / (d₁*e₂ - d₂*e₁) = T := by
  rw [div_eq_iff rank, first, second]
  ring

/-- Bound the unscaled residual even for a singular choice of stops. -/
theorem residual (first : y₁ = a*d₁ - T*e₁ + ε₁)
    (second : y₂ = a*d₂ - T*e₂ + ε₂)
    (err₁ : |ε₁| ≤ b₁) (err₂ : |ε₂| ≤ b₂) :
    |d₂*y₁ - d₁*y₂ - (d₁*e₂ - d₂*e₁)*T| ≤ |d₂| * b₁ + |d₁| * b₂ := by
  have h : d₂*y₁ - d₁*y₂ - (d₁*e₂ - d₂*e₁)*T = d₂*ε₁ - d₁*ε₂ := by
    rw [contrast first second]
    ring
  rw [h]
  apply (abs_sub _ _).trans
  rw [abs_mul, abs_mul]
  exact add_le_add (mul_le_mul_of_nonneg_left err₁ (abs_nonneg d₂))
    (mul_le_mul_of_nonneg_left err₂ (abs_nonneg d₁))

theorem budget (first : y₁ = a*d₁ - T*e₁ + ε₁)
    (second : y₂ = a*d₂ - T*e₂ + ε₂)
    (err₁ : |ε₁| ≤ b₁) (err₂ : |ε₂| ≤ b₂)
    (rank : d₁*e₂ - d₂*e₁ ≠ 0) :
    |(d₂*y₁ - d₁*y₂) / (d₁*e₂ - d₂*e₁) - T| ≤
      (|d₂| * b₁ + |d₁| * b₂) / |d₁*e₂ - d₂*e₁| := by
  have h : ∀ x y : ℝ, y ≠ 0 → x / y - T = (x - y*T) / y := by
    intro x y hy
    rw [sub_div, mul_div_cancel_left₀ T hy]
  rw [h _ _ rank, abs_div]
  exact div_le_div_of_nonneg_right (residual first second err₁ err₂) (abs_nonneg _)

/-- A contrast beyond the allowed noise excludes zero timing change. -/
theorem detect (first : y₁ = a*d₁ - T*e₁ + ε₁)
    (second : y₂ = a*d₂ - T*e₂ + ε₂)
    (err₁ : |ε₁| ≤ b₁) (err₂ : |ε₂| ≤ b₂)
    (resolved : |d₂| * b₁ + |d₁| * b₂ < |d₂*y₁ - d₁*y₂|) : T ≠ 0 := by
  intro zero
  have h := residual first second err₁ err₂
  rw [zero, mul_zero, sub_zero] at h
  exact (not_lt_of_ge h) resolved

/-- Under reciprocal travel the relative clock lead changes sign. -/
theorem reciprocal (travel lead : ℝ) :
    ((travel + lead) + (travel - lead)) / 2 = travel ∧
    ((travel + lead) - (travel - lead)) / 2 = lead := by
  constructor <;> ring

assert_no_sorry contrast
assert_no_sorry recover
assert_no_sorry residual
assert_no_sorry budget
assert_no_sorry detect
assert_no_sorry reciprocal

end ReciprocalSeam.WickFront
