import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Fixed-delay aperture comparison. A shell with projected clock
interval [p,b] has width b-p = 2R. The two identities relating shell
means to the same primitive are inputs. No geometry, source strength
or identification of a physical causal response is inferred here. -/

namespace ReciprocalSeam.ApertureDifference

variable {p a b b₁ b₂ w₁ w₂ s₁ s₂ I e₁ e₂ δ L : ℝ}

/-- Both extremes of the projected clock interval straddle the sender.
The inequality is the blank spacelike margin at the shell centre time. -/
theorem spacelike (early : p < a) (late : a < b) :
    |(p + b) / 2 - a| < (b - p) / 2 := by
  rw [abs_lt]
  constructor <;> linarith

/-- Subtract the two shell totals before interpreting the remaining
central integral. The common early primitive can be arbitrary. -/
theorem cancel {P : ℝ → ℝ}
    (first : w₁ * s₁ = P b₁ - P p) (second : w₂ * s₂ = P b₂ - P p) :
    P b₂ - P b₁ = w₂ * s₂ - w₁ * s₁ := by
  linarith only [first, second]

theorem null {P : ℝ → ℝ}
    (first : w₁ * s₁ = P b₁ - P p) (second : w₂ * s₂ = P b₂ - P p)
    (zero₁ : s₁ = 0) (zero₂ : s₂ = 0) : P b₂ - P b₁ = 0 := by
  rw [cancel first second, zero₁, zero₂, mul_zero, mul_zero, sub_zero]

/-- δ allows error in the cancellation itself. The e's bound the two
absolute shell readings, including any spacelike leakage. -/
theorem budget (pos₁ : 0 ≤ w₁) (pos₂ : 0 ≤ w₂)
    (balance : |I - (w₂ * s₂ - w₁ * s₁)| ≤ δ)
    (leak₁ : |s₁| ≤ e₁) (leak₂ : |s₂| ≤ e₂) :
    |I| ≤ w₁ * e₁ + w₂ * e₂ + δ := by
  obtain ⟨lo, hi⟩ := abs_le.mp balance
  have lo₁ := mul_le_mul_of_nonneg_left (abs_le.mp leak₁).1 pos₁
  have hi₁ := mul_le_mul_of_nonneg_left (abs_le.mp leak₁).2 pos₁
  have lo₂ := mul_le_mul_of_nonneg_left (abs_le.mp leak₂).1 pos₂
  have hi₂ := mul_le_mul_of_nonneg_left (abs_le.mp leak₂).2 pos₂
  rw [abs_le]
  constructor <;> linarith

/-- A predicted central integral above the error allowance forces a
nonzero reading on at least one shell, with the required sign. -/
theorem signed_floor (pos₁ : 0 < w₁) (pos₂ : 0 < w₂)
    (balance : |I - (w₂ * s₂ - w₁ * s₁)| ≤ δ) (prediction : L ≤ I) :
    (L - δ) / (w₁ + w₂) ≤ max (-s₁) s₂ := by
  have h₁ := mul_le_mul_of_nonneg_left (le_max_left (-s₁) s₂) pos₁.le
  have h₂ := mul_le_mul_of_nonneg_left (le_max_right (-s₁) s₂) pos₂.le
  rw [div_le_iff₀ (add_pos pos₁ pos₂)]
  linarith only [h₁, h₂, prediction, (abs_le.mp balance).2]

theorem floor (pos₁ : 0 < w₁) (pos₂ : 0 < w₂)
    (balance : |I - (w₂ * s₂ - w₁ * s₁)| ≤ δ) (prediction : L ≤ I) :
    (L - δ) / (w₁ + w₂) ≤ max |s₁| |s₂| :=
  (signed_floor pos₁ pos₂ balance prediction).trans
    (max_le_max (neg_le_abs s₁) (le_abs_self s₂))

assert_no_sorry spacelike
assert_no_sorry cancel
assert_no_sorry null
assert_no_sorry budget
assert_no_sorry signed_floor
assert_no_sorry floor

end ReciprocalSeam.ApertureDifference
