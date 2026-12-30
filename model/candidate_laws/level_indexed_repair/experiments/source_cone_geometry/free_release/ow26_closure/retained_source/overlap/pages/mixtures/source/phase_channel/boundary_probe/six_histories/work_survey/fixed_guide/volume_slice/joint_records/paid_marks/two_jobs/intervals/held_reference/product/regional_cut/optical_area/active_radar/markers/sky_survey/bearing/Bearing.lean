import Mathlib.Topology.MetricSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ReceivedBearings

/-- Use angular distance for a physical application. A rotation of the
receiving frame preserves the reference separation in this inequality. -/
theorem separation_band {X : Type*} [PseudoMetricSpace X]
    (left right seenLeft seenRight : X) (e : ℝ)
    (hl : dist left seenLeft ≤ e) (hr : dist right seenRight ≤ e) :
    dist left right - 2 * e ≤ dist seenLeft seenRight ∧
      dist seenLeft seenRight ≤ dist left right + 2 * e := by
  have h₁ := dist_triangle left seenLeft right
  have h₂ := dist_triangle seenLeft seenRight right
  have h₃ := dist_triangle seenLeft left seenRight
  have h₄ := dist_triangle left right seenRight
  rw [dist_comm seenRight right] at h₂
  rw [dist_comm seenLeft left] at h₃
  constructor <;> linarith

/-- Two observations of the same static pair may use independently rotated frames. -/
theorem two_gates (reference low high e : ℝ)
    (h₁ : reference - 2 * e ≤ low) (h₂ : high ≤ reference + 2 * e) :
    (high - low) / 4 ≤ e := by linarith

assert_no_sorry separation_band
assert_no_sorry two_gates
end OPH.ReceivedBearings
