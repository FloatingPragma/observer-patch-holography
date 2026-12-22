import Mathlib

namespace OPH.MamenasVisser.LocalPickup

/-- The two-mode pickup preserves the sum of field and store energies. -/
theorem pickup_rotation (field store c s : ℝ) (h : c^2 + s^2 = 1) :
    (c * field + s * store)^2 + (c * store - s * field)^2 =
      field^2 + store^2 := by
  calc
    _ = (c^2 + s^2) * (field^2 + store^2) := by ring
    _ = _ := by rw [h, one_mul]

/-- With orthogonal source and pickup modes, a zero incident field on the
source appointment leaves the first freely evolving midpoint at the
pickup dependent on the signed curl pairing. -/
theorem first_midpoint (h sourceOrientation overlap curlPairing : ℝ)
    (orthogonal : overlap = 0) :
    ((sourceOrientation * overlap) +
      (sourceOrientation * overlap - h^2 * curlPairing * sourceOrientation)) / 2 =
        -(h^2 * curlPairing * sourceOrientation) / 2 := by
  rw [orthogonal]
  ring

/-- The unbiased work reading contains only an even function of the
incident mode. Balanced biased probes differ by a linear interference term. -/
theorem bias_difference (incidence bias c s : ℝ) :
    ((c*bias-s*incidence)^2-(c*bias)^2)/2 -
      ((c*bias+s*incidence)^2-(c*bias)^2)/2 =
        -2*c*s*bias*incidence := by
  ring

/-- The two key intervals are separated from the erased band under the
calibrated absolute energy-meter error. -/
theorem resolution (errPos errNeg : ℝ)
    (hp : |errPos| ≤ 1/10000) (hn : |errNeg| ≤ 1/10000) :
    (((4/5 : ℝ) * (1/4) - (3/5)*(1/96))^2 - ((4/5 : ℝ)*(1/4))^2)/2 +
        errPos < -(1/5000) ∧
     (1/5000) < (((4/5 : ℝ)*(1/4) + (3/5)*(1/96))^2 -
        ((4/5 : ℝ)*(1/4))^2)/2 + errNeg := by
  rcases abs_le.mp hp with ⟨hp1, hp2⟩
  rcases abs_le.mp hn with ⟨hn1, hn2⟩
  constructor <;> norm_num <;> linarith

end OPH.MamenasVisser.LocalPickup
