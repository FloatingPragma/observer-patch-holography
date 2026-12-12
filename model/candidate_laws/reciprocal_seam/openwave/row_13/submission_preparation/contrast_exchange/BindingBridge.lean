import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Binding inequalities for the observer's declared material meter.
The finite source moments and boundary census are checked by binding_bridge.py.
These implications do not identify the material meter with primary repair.
-/
namespace ReciprocalSeam.BindingBridge

/-- The open-gateway charged source lies below every breakup floor on this family. -/
theorem charged_binding_margin {κ g : ℝ} (h : 9 * g < 2 * κ) :
    12 * κ + 27 * g / 2 < 15 * κ := by
  linarith

/-- The neutral source needs a weaker contrast-to-exchange inequality. -/
theorem neutral_binding_margin {κ g : ℝ} (h : 14 * g < 5 * κ) :
    11 * κ + 14 * g < 16 * κ := by
  linarith

/-- One family suffices for both source preparations, including zero exchange. -/
theorem both_binding_margins {κ g : ℝ} (hg : 0 ≤ g) (h : 9 * g < 2 * κ) :
    (12 * κ + 27 * g / 2 < 15 * κ) ∧
    (11 * κ + 14 * g < 16 * κ) := by
  constructor
  · exact charged_binding_margin h
  · apply neutral_binding_margin
    linarith

/-- Energy conservation and the occupied-boundary operator inequality bound
the charged connected-occupation reading at every separate exposure. -/
theorem charged_connected_bound {κ g p : ℝ} (hκ : 0 < κ)
    (meter : 11 * κ + 4 * κ * (1 - p) ≤ 12 * κ + 27 * g / 2) :
    (3 * κ - 27 * g / 2) / (4 * κ) ≤ p := by
  apply (div_le_iff₀ (show 0 < 4 * κ by linarith)).2
  nlinarith

theorem neutral_connected_bound {κ g p : ℝ} (hκ : 0 < κ)
    (meter : 10 * κ + 6 * κ * (1 - p) ≤ 11 * κ + 14 * g) :
    (5 * κ - 14 * g) / (6 * κ) ≤ p := by
  apply (div_le_iff₀ (show 0 < 6 * κ by linarith)).2
  nlinarith

theorem charged_eight_bound {p : ℝ} (meter : 88 + 32 * (1 - p) ≤ 219 / 2) :
    21 / 64 ≤ p := by
  linarith

theorem neutral_eight_bound {p : ℝ} (meter : 80 + 48 * (1 - p) ≤ 102) :
    13 / 24 ≤ p := by
  linarith

/-- Source and fragments carry the same total stock number. -/
theorem common_stock_offset_cancels (threshold mean offset number : ℝ) :
    (threshold + offset * number) - (mean + offset * number) = threshold - mean := by
  ring

def gramDet (m₀ m₁ m₂ m₃ m₄ : ℝ) : ℝ :=
  m₀ * (m₂ * m₄ - m₃ ^ 2) - m₁ * (m₁ * m₄ - m₂ * m₃) +
    m₂ * (m₁ * m₃ - m₂ ^ 2)

/-- A source with a quadratic annihilating polynomial has a dependent
three-column Krylov Gram matrix. A two-spectral-value Hamiltonian satisfies
these recurrences, with coefficients given by its two eigenvalues. -/
theorem quadratic_recurrence_zero_det (a b m₀ m₁ m₂ m₃ m₄ : ℝ)
    (h₂ : m₂ = a * m₁ + b * m₀)
    (h₃ : m₃ = a * m₂ + b * m₁)
    (h₄ : m₄ = a * m₃ + b * m₂) : gramDet m₀ m₁ m₂ m₃ m₄ = 0 := by
  simp only [gramDet, h₄, h₃, h₂]
  ring

/-- Exact moments of twice the charged-source material meter. -/
theorem charged_gram_det : gramDet 1 202 40821 8253317 1669661050 = 343528 := by
  norm_num [gramDet]

theorem neutral_gram_det : gramDet 1 187 34987 6549929 1227118996 = 349286 := by
  norm_num [gramDet]

theorem charged_no_quadratic_recurrence : ¬ ∃ a b : ℝ,
    40821 = a * 202 + b ∧ 8253317 = a * 40821 + b * 202 ∧
    1669661050 = a * 8253317 + b * 40821 := by
  rintro ⟨a, b, h₂, h₃, h₄⟩
  have zero := quadratic_recurrence_zero_det a b 1 202 40821 8253317 1669661050
    (by simpa using h₂) h₃ h₄
  rw [charged_gram_det] at zero
  norm_num at zero

theorem neutral_no_quadratic_recurrence : ¬ ∃ a b : ℝ,
    34987 = a * 187 + b ∧ 6549929 = a * 34987 + b * 187 ∧
    1227118996 = a * 6549929 + b * 34987 := by
  rintro ⟨a, b, h₂, h₃, h₄⟩
  have zero := quadratic_recurrence_zero_det a b 1 187 34987 6549929 1227118996
    (by simpa using h₂) h₃ h₄
  rw [neutral_gram_det] at zero
  norm_num at zero

end ReciprocalSeam.BindingBridge
