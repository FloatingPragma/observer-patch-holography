import Mathlib.Tactic

namespace OPH.MamenasVisser.CurrentPole

/-- g and y are the measured weak and hypercharge settings. The incoming
photon direction uses pole weighting a and the material coupling weighting b. -/
theorem photon_on_neutral (g y a b norm : ℝ) :
    (g * (a*y/norm) - b*y*(g/norm))/2 = (a-b)*g*y/(2*norm) := by
  ring

theorem matching_weights_of_dark_neutral (g y a b norm : ℝ)
    (hg : g ≠ 0) (hy : y ≠ 0) (hn : norm ≠ 0)
    (h : (g * (a*y/norm) - b*y*(g/norm))/2 = 0) :
    a = b := by
  rw [photon_on_neutral] at h
  have hzero : (a-b)*g*y = 0 := (div_eq_zero_iff.mp h).resolve_right (mul_ne_zero (by norm_num) hn)
  exact sub_eq_zero.mp ((mul_eq_zero.mp ((mul_eq_zero.mp hzero).resolve_right hy)).resolve_right hg)

/-- A common change of radial scale cancels from the ratio of squared poles.
A change in the charged mass row alone enters quadratically. -/
theorem relative_radial_scale (w z scale charged : ℝ) (hs : scale ≠ 0) :
    ((charged*scale*w)/(scale*z))^2 = charged^2*(w/z)^2 := by
  field_simp

end OPH.MamenasVisser.CurrentPole
