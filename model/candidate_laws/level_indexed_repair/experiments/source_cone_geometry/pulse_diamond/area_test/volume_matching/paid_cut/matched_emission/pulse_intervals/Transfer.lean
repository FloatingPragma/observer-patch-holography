import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.PulseTransfer

/-- Under a monotone receiver calibration, two intervals ending on the very
same receipt have strictly different lengths if their starts are ordered. -/
theorem ending_together {a b c : ℝ} (starts : a < b) : c - b < c - a := by
  linarith only [starts]

/-- The sender's reference endpoints are six credits apart and its science
endpoints three apart. Distinct offsets on the two doors cancel in both
differences. On placement 11 the receiver reads six and four. -/
theorem uniform_date_error {s e r₀ r₂ t₀ t₁ : ℝ}
    (reference : 6 = 6 * s + r₂ - r₀)
    (science : 4 = 3 * s + t₁ - t₀)
    (hr₀ : r₀ ≤ e) (hr₂ : -e ≤ r₂) (ht₀ : -e ≤ t₀) (ht₁ : t₁ ≤ e) :
    (1:ℝ)/3 ≤ e := by
  linarith only [reference, science, hr₀, hr₂, ht₀, ht₁]

end OPH.PulseTransfer
