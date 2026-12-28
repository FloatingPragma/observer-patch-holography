import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.AreaCalibration

/-- A is the area of the same mounted face in each source preparation.
The physical entropy implication gives the odd-minus-even mean contrast.
Only the odd group's upper cap and the even group's nonnegativity enter. -/
theorem calibration_floor (eta even odd lightArea info : ℝ)
    (positive : 0 < eta) (nonneg : 0 ≤ even)
    (contrast : 2 * eta * (odd-even) = info)
    (cap : odd ≤ 1089/8192 * lightArea) :
    4096/1089 * info ≤ eta * lightArea := by
  nlinarith only [contrast, mul_nonneg positive.le nonneg,
    mul_le_mul_of_nonneg_left cap positive.le]

theorem repeat_floor (eta even odd lightArea info : ℝ)
    (positive : 0 < eta) (nonneg : 0 ≤ even)
    (contrast : 2 * eta * (odd-even) = info)
    (cap : odd ≤ lightArea/8) :
    4 * info ≤ eta * lightArea := by
  nlinarith only [contrast, mul_nonneg positive.le nonneg,
    mul_le_mul_of_nonneg_left cap positive.le]

end OPH.AreaCalibration
