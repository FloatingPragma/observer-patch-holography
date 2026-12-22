import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
# A clock return in Reply

The scores use a vacant receiver, two single partners and a blank
comparison hand on the second partner. The orbit bound uses the three
spectral amplitudes at the detector. Their numerical calibration is
checked separately on the received preparation.
-/

namespace UnisonReply.Return

noncomputable def score (c h : ℝ) := -c - (1+h)/2

theorem read_iff {c d h : ℝ} (lo : c < d) (hi : d < c+1/2)
    (active : h = 1 ∨ h = -1) :
    (score d 0 < score c h ↔ h = -1) ∧ (score c h < score d 0 ↔ h = 1) := by
  unfold score
  rcases active with rfl|rfl <;> constructor <;> constructor <;> intro <;> linarith

theorem baseline {c d : ℝ} (lo : c < d) : score d 0 < score c 0 := by
  unfold score
  linarith

/-- Outward-rounded necessary price bounds from four comparisons in
1990003. No binary code of the previous sign, followed by a common
price function, meets them. The assertion concerns that reader alone. -/
theorem no_bit (price : Bool → ℝ) (neg blank pos : Bool)
    (a : price neg ≤ 0.324) (b : 0.478 ≤ price blank)
    (c : price blank ≤ 0.582) (d : 0.894 ≤ price pos) : False := by
  cases neg <;> cases blank <;> cases pos <;> linarith

/-- Even separately chosen phases for all three sectors obey the bound. -/
theorem orbit (x y z u v w : ℂ) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hw : ‖w‖ = 1) :
    ‖x*u + y*v + z*w‖^2 ≤ (‖x‖ + ‖y‖ + ‖z‖)^2 := by
  apply pow_le_pow_left₀ (norm_nonneg _)
  calc
    _ ≤ ‖x*u+y*v‖ + ‖z*w‖ := norm_add_le _ _
    _ ≤ (‖x*u‖ + ‖y*v‖) + ‖z*w‖ := add_le_add_left (norm_add_le _ _) _
    _ = _ := by simp only [norm_mul, hu, hv, hw, mul_one]

/-- The rounded envelopes are inequalities, not exact measured values. -/
theorem time_only (x y z u v w : ℂ) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hw : ‖w‖ = 1)
    (hx : ‖x‖ ≤ 0.1933) (hy : ‖y‖ ≤ 0.2409) (hz : ‖z‖ ≤ 0.2691) :
    ‖x*u + y*v + z*w‖^2 < 0.495 := by
  apply lt_of_le_of_lt (orbit x y z u v w hu hv hw)
  have h : ‖x‖ + ‖y‖ + ‖z‖ ≤ (0.7033 : ℝ) := by linarith
  have hn : 0 ≤ ‖x‖ + ‖y‖ + ‖z‖ :=
    add_nonneg (add_nonneg (norm_nonneg _) (norm_nonneg _)) (norm_nonneg _)
  exact lt_of_le_of_lt (pow_le_pow_left₀ hn h 2) (by norm_num)

assert_no_sorry read_iff
assert_no_sorry baseline
assert_no_sorry no_bit
assert_no_sorry orbit
assert_no_sorry time_only
end UnisonReply.Return
