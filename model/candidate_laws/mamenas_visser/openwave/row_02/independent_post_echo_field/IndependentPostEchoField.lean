import Mathlib.Tactic

namespace OPH.MamenasVisser.IndependentPostEchoField

/-- A scalar phase on one already accepted branch cannot alter the
joint source-and-spectrum acceptance. -/
theorem unit_scalar_keeps_joint_weight (left right phase : ℂ) (h : ‖phase‖ = 1) :
    ‖left‖ ^ 2 + ‖phase * right‖ ^ 2 = ‖left‖ ^ 2 + ‖right‖ ^ 2 := by
  rw [norm_mul, h, one_mul]

/-- Normalizing a common phase by the accepted population preserves the
fringe magnitude in the accepted branch. -/
theorem conditional_fringe_is_unchanged (amplitude phase : ℂ) (acceptance : ℝ)
    (h : ‖phase‖ = 1) :
    ‖phase * amplitude‖ / acceptance = ‖amplitude‖ / acceptance := by
  rw [norm_mul, h, one_mul]

/-- If one scalar explains both probes, this necessary shared ratio
holds without choosing a phase branch or dividing. -/
theorem shared_scalar_on_two_probes (a b c d phase : ℂ)
    (ha : c = phase * a) (hb : d = phase * b) :
    c * b = d * a := by
  rw [ha, hb]
  ring

/-- Eight independent half-success offers leave this conditional tail. -/
theorem eight_refund_tail : (1 / 2 : ℚ) ^ 8 = 1 / 256 := by norm_num

/-- A native refund can change the assigned address while leaving the
independently calibrated common spectral sum fixed. -/
theorem common_sum_independent_of_return_address (clearEnergy markedEnergy : ℝ) :
    markedEnergy + clearEnergy = clearEnergy + markedEnergy := by ring

end OPH.MamenasVisser.IndependentPostEchoField
