import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MamenasVisser.ObserverClockComparison

/-- The observers report two nonzero time intervals at each endpoint.
The ratio compares their duration stretch to their spectral-period stretch. -/
def clockRatio (durationE durationR periodE periodR : ℚ) : ℚ :=
  durationR * periodE / (durationE * periodR)

/-- An independent choice of time units at each endpoint cancels. -/
theorem units_cancel (te tr pe pr ue ur : ℚ)
    (he : te ≠ 0) (hr : pr ≠ 0) (hue : ue ≠ 0) (hur : ur ≠ 0) :
    clockRatio (ue*te) (ur*tr) (ue*pe) (ur*pr) = clockRatio te tr pe pr := by
  unfold clockRatio
  field_simp

/-- The ratio equals one exactly when a single positive transfer factor gives
both reported intervals. All quantities here are finite rational readouts. -/
theorem same_factor_iff (te tr pe pr : ℚ)
    (hte : 0 < te) (hpe : 0 < pe) (hpr : 0 < pr) :
    clockRatio te tr pe pr = 1 ↔ ∃ k : ℚ, 0 < k ∧ tr = k*te ∧ pr = k*pe := by
  unfold clockRatio
  rw [div_eq_iff (mul_ne_zero hte.ne' hpr.ne'), one_mul]
  constructor
  · intro h
    refine ⟨pr/pe, div_pos hpr hpe, ?_, ?_⟩
    · field_simp
      linarith only [h]
    · field_simp
  · rintro ⟨k, _, rfl, rfl⟩
    ring

/-- The public stopped-clock counts have the same number of returns in each
arm, so an integer cross product orders the empirical mean ratios exactly. -/
theorem recorded_tag_ratios_ordered :
    (1614593339 : ℕ) * 3179995792 < 1617957305 * 3217716375 := by decide

assert_no_sorry units_cancel
assert_no_sorry same_factor_iff
assert_no_sorry recorded_tag_ratios_ordered
end MamenasVisser.ObserverClockComparison
