import Mathlib

set_option autoImplicit false

namespace OPH.NativeUniformWork

theorem uniform_response_span
    (exchange contact site rest a b c d : ℝ)
    (conservation : contact + site = 0) :
    a * exchange + b * (contact - exchange) + c * site + d * rest =
      (a - b) * exchange + (c - b) * site + d * rest := by
  have hc : contact = -site := by linarith
  rw [hc]
  ring

theorem total_collar_work_zero
    (contact site rest : ℝ)
    (conservation : contact + site = 0)
    (same_energy_law : rest = 0) :
    contact + site + rest = 0 := by
  linarith

theorem held_entropy_separation
    (predicted observed : ℝ)
    (prediction_upper : predicted ≤ (0.029198717 : ℝ))
    (observation_lower : (0.033888257 : ℝ) ≤ observed) :
    predicted - observed < (-0.004689539 : ℝ) := by
  linarith

theorem no_held_identification
    (predicted observed : ℝ)
    (prediction_upper : predicted ≤ (0.029198717 : ℝ))
    (observation_lower : (0.033888257 : ℝ) ≤ observed) :
    predicted ≠ observed := by
  linarith

#print axioms uniform_response_span
#print axioms total_collar_work_zero
#print axioms held_entropy_separation
#print axioms no_held_identification

end OPH.NativeUniformWork
