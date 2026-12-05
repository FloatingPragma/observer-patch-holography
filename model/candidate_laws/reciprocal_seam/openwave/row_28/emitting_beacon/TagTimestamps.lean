import Mathlib

namespace OPH.TagTimestamps

/-!
Finite kernel for paired emitter and receiver marks. The affine relation
comes from prompt radial flight on the stated effective constant-H branch,
not from identifying an archived book version with time.
-/

theorem same_step_of_affine_clocks
    (x₀ x₁ x₂ y₀ y₁ y₂ m k q : ℝ)
    (h₀ : y₀ = m * x₀ + k) (h₁ : y₁ = m * x₁ + k) (h₂ : y₂ = m * x₂ + k)
    (he : x₂ - x₁ = q * (x₁ - x₀)) :
    y₂ - y₁ = q * (y₁ - y₀) := by
  rw [h₀, h₁, h₂]
  calc
    m * x₂ + k - (m * x₁ + k) = m * (x₂ - x₁) := by ring
    _ = q * (m * x₁ + k - (m * x₀ + k)) := by rw [he]; ring

theorem fitted_third_and_held_fourth
    (y₀ y₁ y₂ y₃ q : ℝ)
    (h₂ : y₂ - y₁ = q * (y₁ - y₀)) (h₃ : y₃ - y₂ = q * (y₂ - y₁)) :
    y₃ = y₀ - (y₀ - y₁) * (1 + q + q^2) := by
  have a : y₂ = y₁ + q * (y₁ - y₀) := by linarith
  calc
    y₃ = y₂ + q * (y₂ - y₁) := by linarith
    _ = y₀ - (y₀ - y₁) * (1 + q + q^2) := by rw [a]; ring

theorem constant_rate_has_no_resolved_drift
    (y₀ a b : ℝ) (hab : a = b) :
    (y₀ + a + b) - (y₀ + a) = (y₀ + a) - y₀ := by rw [hab]; ring

theorem exact_fourth_control :
    (1 : ℚ) - (1 - 7/15) * (1 + 1/2 + (1/2)^2) = 1/15 := by norm_num

end OPH.TagTimestamps
