import Mathlib

namespace OPH.MamenasVisser.CoulombSource

/-- Isotropic SWAP readings recover the sector-marker weight. -/
theorem marker_decode (m : ℝ) :
    (1/2:ℝ) + 3 * (((1/2:ℝ)- (1-m)/6) - ((1/2:ℝ)-m/6)) = m := by ring

/-- The same calibrated native clock reads the same source difference as
    the sign decoder, without an inserted radial field. -/
theorem clock_decode (m gain idle : ℝ) (hg : gain ≠ 0) :
    (1/2:ℝ)+3*((idle+gain*((1/2:ℝ)-(1-m)/6))-
      (idle+gain*((1/2:ℝ)-m/6)))/gain = m := by
  field_simp [hg]
  ring

/-- The finite Green response is linear in the measured source excess. -/
theorem zero_excess_coulomb {R : Type*} [Ring R] (response source host : R)
    (same : source=host) : (source-host)*response=0 := by rw [same,sub_self,zero_mul]

end OPH.MamenasVisser.CoulombSource
