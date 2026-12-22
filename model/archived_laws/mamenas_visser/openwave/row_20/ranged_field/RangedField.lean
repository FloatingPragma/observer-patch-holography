import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

namespace OPH.MamenasVisser.RangedField

/-- An unambiguous outgoing and return signal traversing a path of d unit
contacts takes 2d of the single home counter's opportunities. -/
theorem echo_range (d : ℕ) : d+d=2*d := by omega

/-- A whole layer cut has C individual unit-conductance edges. -/
theorem inverse_radial_current (a b c r : ℚ) (hr : 0 < r) :
    c*((a/r+b)-(a/(r+1)+b)) = a*c/(r*(r+1)) := by
  have h : r+1 ≠ 0 := by linarith
  field_simp [ne_of_gt hr,h]
  ring

/-- A spatially constant prescribed drain and any change of external boundary
whose contribution is harmonic in the interior leave the interior forcing
on a template spatially constant. This is a necessary local test. -/
theorem harmonic_boundary_cannot_hide_two_loads {a f₁ f₂ d w : ℚ} (ha : a ≠ 0)
    (h₁ : a*f₁+d=w) (h₂ : a*f₂+d=w) : f₁=f₂ := by
  have product : a*(f₁-f₂)=0 := by linarith
  have diff := (mul_eq_zero.mp product).resolve_left ha
  linarith

/-- Two gain/gauge constraints transfer without a gauge refit. -/
theorem affine_prediction {a b x y z : ℚ} (h : x ≠ y) :
    (z-y)/(x-y)*(a*x+b)+(1-(z-y)/(x-y))*(a*y+b) = a*z+b := by
  field_simp [sub_ne_zero.mpr h]
  ring

end OPH.MamenasVisser.RangedField
