import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.ApertureFilters

/-- The change in population variance of two equally frequent setting means
when they are paired as (neither, both) and (first, second). -/
theorem contrast (p q : ℝ) :
    ((p + q)^2 - (p - q)^2) / 4 = p * q := by ring

/-- Two pilot switches have responses (p,r) and (q,s) on the selected pair
of apertures. The two frozen linear filters return opposite contrasts. -/
theorem pilot_filters (p r q s : ℝ) :
    (((s-r)*p + (p-q)*r) * ((s-r)*q + (p-q)*s) = (p*s - r*q)^2) ∧
    (((s+r)*p + (-q-p)*r) * ((s+r)*q + (-q-p)*s) = -(p*s - r*q)^2) := by
  constructor <;> ring

end OPH.ApertureFilters
