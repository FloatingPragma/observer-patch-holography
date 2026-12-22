import Mathlib

namespace OPH.MamenasVisser.VisitPotential

/-- Diagnostic visits count from a first-hit record and a target-started escape reading. -/
theorem first_hit_voltage {visits hit diagonal escape : ℝ} (positive : 0 < escape)
    (renewal : visits = hit * diagonal) (calibration : diagonal * escape = 1) :
    visits = hit / escape := by
  apply (eq_div_iff (ne_of_gt positive)).mpr
  rw [renewal,mul_assoc,calibration,mul_one]

/-- The two clock rungs do not need a potential zero to compare these returns. -/
theorem two_receiver_drop {a b h k g f : ℝ} (pg : 0 < g) (pf : 0 < f)
    (left : a * g = h) (right : b * f = k) :
    a - b = h/g - k/f := by
  have ha : a = h/g := (eq_div_iff (ne_of_gt pg)).2 left
  have hb : b = k/f := (eq_div_iff (ne_of_gt pf)).2 right
  rw [ha,hb]

/-- Symmetric six-way material offers with the observed half transfer give
    the measured variance and diffusion coefficient of each coordinate. -/
theorem axis_standard (p : ℝ) (h : p = (1/6 : ℝ) * (1/2)) :
    2*p = 1/6 ∧ p = 1/12 := by constructor <;> linarith

end OPH.MamenasVisser.VisitPotential
