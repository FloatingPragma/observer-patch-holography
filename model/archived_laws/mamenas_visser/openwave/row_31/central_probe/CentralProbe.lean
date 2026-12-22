import Mathlib.Tactic

namespace OPH.MamenasVisser.CentralProbe

/-- Interior recurrence together with the source boundary condition. -/
theorem secular_factor {r g z : ℂ} (interior : 4*z*r = (1+r)^2)
    (root : 2*z = g*(1+r)) : (1+r)*(1+(1-2*g)*r) = 0 := by
  linear_combination -interior + 2*r*root

theorem unique_local_tail {r g z : ℂ} (interior : 4*z*r = (1+r)^2)
    (root : 2*z = g*(1+r)) (notEdge : 1+r ≠ 0) :
    (2*g-1)*r = 1 ∧ (2*g-1)*z = g^2 := by
  have h := (mul_eq_zero.mp (secular_factor interior root)).resolve_left notEdge
  have hr : (2*g-1)*r = 1 := by linear_combination -h
  exact ⟨hr, by linear_combination (2*g-1)/2*root + g/2*hr⟩

/-- A half-probability source turn lies at the tail's unit-radius boundary. -/
theorem fair_booking (u : ℂ) : 2*((1+u)/2)-1 = u := by ring

end OPH.MamenasVisser.CentralProbe

