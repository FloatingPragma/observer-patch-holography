import Mathlib.Tactic

namespace OPH.RecoilRuler

/-- Two distinct measured recoil angles fix the angular line. -/
theorem line_unique {a b c d x z : ℝ} (different : x ≠ z)
    (first : a + b*x = c + d*x) (second : a + b*z = c + d*z) :
    a = c ∧ b = d := by
  have prod : (b-d)*(x-z) = 0 := by linear_combination first - second
  have slope : b = d := sub_eq_zero.mp ((mul_eq_zero.mp prod).resolve_right (sub_ne_zero.mpr different))
  subst d
  exact ⟨by linarith, rfl⟩

/-- Equal centre-of-momentum magnitudes p, in units of target rest mass.
The angular intercept and slope determine the squared projectile rest mass. -/
theorem mass_from_line {g e p m : ℝ} (nonzero : g ≠ 0)
    (target : g^2 = 1 + p^2) (projectile : e^2 = m^2 + p^2) :
    1 + ((1 + e/g)*g^2)*(e/g - 1) = m^2 := by
  have cancel : (1 + e/g)*g^2*(e/g-1) = e^2-g^2 := by
    field_simp
    ring
  rw [cancel]
  linarith

/-- Kinetic energy taken by a target requires an unchanged projectile to
leave with strictly smaller momentum in the target's rest frame. -/
theorem outgoing_smaller {p q m e f : ℝ} (p0 : 0 < p) (q0 : 0 ≤ q)
    (f0 : 0 < f) (loss : f < e)
    (before : e^2 = m^2 + p^2) (after : f^2 = m^2 + q^2) : q < p := by
  by_contra! larger
  have := mul_nonneg (sub_nonneg.mpr larger) (add_nonneg q0 p0.le)
  nlinarith [mul_pos (sub_pos.mpr loss) (by linarith : 0 < e+f)]

end OPH.RecoilRuler
