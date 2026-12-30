import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ClockRangeDifference

/-- A squared work range is calibrated by two self and two reciprocal purchases. -/
noncomputable def square (aa bb ab : ℝ) := (aa + bb - 2 * ab) / 3

/-- Four ranges determine a difference of clock responses independently of the
four self-purchase readings. Multiply by W when comparing equal captured amounts. -/
theorem four_ranges (pp qq yy zz py pz qy qz W : ℝ) :
    W * (3/2) * (square pp zz pz + square qq yy qy
                - square pp yy py - square qq zz qz)
      = W * (py - qy - pz + qz) := by unfold square; ring

/-- Propagate the independent allowances of the earlier ruler and the later clocks. -/
theorem prediction_band (reading W ruler limit phase e b : ℝ)
    (nonneg : 0 ≤ W) (calibration : |limit - ruler| ≤ e) (door : |phase| ≤ b)
    (law : reading = W * limit + phase) :
    |reading - W * ruler| ≤ W * e + b := by
  rw [law, show W * limit + phase - W * ruler = W * (limit - ruler) + phase by ring]
  calc
    _ ≤ |W * (limit - ruler)| + |phase| := abs_add_le _ _
    _ ≤ _ := by rw [abs_mul, abs_of_nonneg nonneg]; gcongr

assert_no_sorry four_ranges
assert_no_sorry prediction_band
end OPH.ClockRangeDifference
