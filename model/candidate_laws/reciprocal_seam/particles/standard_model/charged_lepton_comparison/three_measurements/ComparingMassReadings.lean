import Mathlib.Tactic

namespace ReciprocalSeam.ComparingMassReadings

/-- Threshold spacings are independent of the zero and positive energy unit.
    The cross product avoids a division when testing experimental intervals. -/
theorem common_energy_spacing (a b c offset gain : ℝ) :
    ((offset + gain*b) - (offset + gain*a)) * (c-a) =
    ((offset + gain*c) - (offset + gain*a)) * (b-a) := by ring

/-- If zero-impulse work and inverse recoil curvature measure one rest
    quantity up to a common origin and unit, two distinct readings fix the
    third without a lepton mass or a light-speed calibration. -/
theorem predict_held_work (x y z a b c offset gain : ℝ) (hxy : x ≠ y)
    (h₁ : a = offset+gain*x) (h₂ : b = offset+gain*y) (h₃ : c = offset+gain*z) :
    c = a+(b-a)*(z-x)/(y-x) := by
  rw [h₁,h₂,h₃]
  field_simp [sub_ne_zero.mpr (Ne.symm hxy)]
  ring

/-- Normalize the actual work by the measured positive curvature D and
    write g = (cp₁/D)², r = rest/D. If translation phase is proportional
    to momentum, the three impulses π/6, π/3, π/2 cannot lie on any one
    relativistic rest shell, even with free speed and rest energy. -/
theorem three_kicks_exclude_one_shell (r g : ℝ)
    (first : g = (1-Real.sqrt 3/2)^2 + 2*r*(1-Real.sqrt 3/2))
    (second : 4*g = (1/2:ℝ)^2 + 2*r*(1/2))
    (third : 9*g = 1 + 2*r) : False := by
  have hg : g = 1/2 := by linarith
  have hr : r = 7/4 := by linarith
  rw [hg,hr] at first
  have sq := Real.sq_sqrt (show 0 ≤ (3:ℝ) by norm_num)
  have forced : Real.sqrt 3 = 19/11 := by nlinarith
  rw [forced] at sq
  norm_num at sq

/-- Equal signed velocity readings at two launches with unequal energy gains
    exclude even an unspecified single-valued energy law of that velocity on
    the reported packet. -/
theorem same_current_different_work (D v : ℝ) (hD : 0 < D) (f : ℝ → ℝ)
    (first : f v = D/2) (second : f v = 3*D/2) : False := by linarith

end ReciprocalSeam.ComparingMassReadings
