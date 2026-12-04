import Mathlib

namespace OPH.ReciprocalSeam.OW28

/-- Scale-free exclusion for the exact native graph receipt d=(2,4,6), s=(1,4,8).
The measured second cross fixes h x = sinh(x)/(2 cosh(x)); the third then
requires an impossible equality. x>0 is the putative optical curvature scale. -/
theorem held_passive_return_excludes_positive_optical_radius
    (x : ℝ) (hx : 0 < x)
    (near_second : Real.sinh x = 2 * Real.cosh x * Real.sinh (x / 4)) :
    (4 * Real.cosh x ^ 2 - 1) * Real.sinh (x / 4) < Real.sinh (2 * x) := by
  have hpos : 0 < Real.sinh (x / 4) := Real.sinh_pos_iff.mpr (by positivity)
  rw [Real.sinh_two_mul, near_second]
  nlinarith

end OPH.ReciprocalSeam.OW28
