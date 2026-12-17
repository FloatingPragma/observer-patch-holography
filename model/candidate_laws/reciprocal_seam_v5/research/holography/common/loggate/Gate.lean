import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A local eligibility test, regardless of the activity of other contacts.
Measured masses, proper-area calibration and the transmission order are separate inputs. -/

namespace V5Common.LogGate

open Real

theorem fair {p₀ p₁ m₀ m₁ : ℝ} (h₀ : 0 < p₀) (h₁ : 0 < p₁)
    (g₀ : 0 < m₀) (g₁ : 0 < m₁) (balance : p₀*m₀ = p₁*m₁) :
    log p₀ - log p₁ = -log m₀ - (-log m₁) := by
  have h := congrArg Real.log balance
  rw [Real.log_mul h₀.ne' g₀.ne', Real.log_mul h₁.ne' g₁.ne'] at h
  linarith

/-- The unbalanced case gives an exact empirical residual for each transfer. -/
theorem defect {p₀ p₁ m₀ m₁ : ℝ} (h₀ : 0 < p₀) (h₁ : 0 < p₁)
    (g₀ : 0 < m₀) (g₁ : 0 < m₁) :
    (log p₀ - log p₁) + (-log m₁ - (-log m₀)) =
      log (p₀*m₀) - log (p₁*m₁) := by
  rw [Real.log_mul h₀.ne' g₀.ne', Real.log_mul h₁.ne' g₁.ne']
  ring

/-- For any fixed detector with positive calibration the same equation is
the exact condition on the two surveyed areas. No absolute area is required. -/
theorem calibration {p₀ p₁ m₀ m₁ : ℝ} (h₀ : 0 < p₀) (h₁ : 0 < p₁)
    (g₀ : 0 < m₀) (g₁ : 0 < m₁) (balance : p₀*m₀ = p₁*m₁)
    (η A₀ A₁ : ℝ) :
    log p₀ - log p₁ + η*(A₁-A₀) = 0 ↔
    -log m₀ - η*A₀ = -log m₁ - η*A₁ := by
  rw [fair h₀ h₁ g₀ g₁ balance]
  constructor <;> intro <;> linarith

theorem independent (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    -log (p*q) = -log p + -log q := by
  rw [Real.log_mul hp.ne' hq.ne']
  ring

/-- The same signed response follows with bounded calibration errors. -/
theorem interval {s A₀ A₁ η e₀ e₁ a₀ a₁ b : ℝ}
    (gain : s = a₀-a₁) (h₀ : |a₀-η*A₀-b| ≤ e₀)
    (h₁ : |a₁-η*A₁-b| ≤ e₁) : |s+η*(A₁-A₀)| ≤ e₀+e₁ := by
  rw [abs_le] at h₀ h₁ ⊢
  constructor <;> linarith

theorem transmission {h A B t : ℝ} (pos : 0 < h)
    (order : A < B) (surplus : 0 < h*t) :
    (1-t)*B + t*A < B := by
  have hp : 0 < t := pos_of_mul_pos_right surplus pos.le
  linarith [mul_lt_mul_of_pos_left order hp]

assert_no_sorry fair
assert_no_sorry defect
assert_no_sorry calibration
assert_no_sorry independent
assert_no_sorry interval
assert_no_sorry transmission

end V5Common.LogGate
