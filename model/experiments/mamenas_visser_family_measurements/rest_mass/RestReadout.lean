import ObserverPatchHolography.EinsteinBranch.RecordMass
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

namespace OPH.MamenasVisser.RestReadout

/-- The exact recoil identity for a finite two-tick guide at any wavelength. -/
theorem finite_recoil (g d q : ℝ)
    (h : Real.cos (2*(g+d)) = Real.cos (2*g)*Real.cos (2*q)) :
    Real.sin (2*g)*Real.sin (2*d) =
    Real.cos (2*g)*(Real.cos (2*d)-Real.cos (2*q)) := by
  rw [mul_add, Real.cos_add] at h
  linear_combination -h

/-- On a common mass shell the energy and momentum transfer already fix the
    rest energy. An independent standing line can test the premise. -/
theorem recoil_rest_energy (e0 de p c : ℝ) (hd : de ≠ 0)
    (h : (e0+de)^2 = e0^2+c^2*p^2) :
    e0 = (c^2*p^2-de^2)/(2*de) :=
  OPH.EinsteinBranch.RecordMass.mass_shell_increment e0 de p c hd h

end OPH.MamenasVisser.RestReadout

