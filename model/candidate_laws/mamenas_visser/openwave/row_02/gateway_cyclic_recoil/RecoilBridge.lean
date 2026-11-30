import Mathlib

namespace OPH.MamenasVisser.GatewayCyclicRecoil

/-- Two centred readings on the five-site chart have an ordinary conserved sum
    when they share the cyclic zero of the incident pair. -/
theorem centred_sum (marked probe : Int)
    (hm : -2 ≤ marked ∧ marked ≤ 2) (hp : -2 ≤ probe ∧ probe ≤ 2)
    (reciprocal : (marked + probe) % 5 = 0) :
    marked + probe = 0 := by omega

/-- The standing angle follows from the measured finite circular-line gain
    and independently read cyclic translation angle. -/
theorem standing_from_gain (g q delta : ℝ)
    (standing : Real.cos g ≠ 0) (moving : Real.sin delta ≠ 0)
    (shell : Real.cos (g + delta) = Real.cos g * Real.cos q) :
    Real.tan g = (Real.cos delta - Real.cos q) / Real.sin delta := by
  rw [Real.tan_eq_sin_div_cos]
  apply (div_eq_div_iff standing moving).2
  rw [Real.cos_add] at shell
  nlinarith

end OPH.MamenasVisser.GatewayCyclicRecoil
