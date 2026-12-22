import Mathlib

namespace OPH.MamenasVisser.ClosedImpulse

/-- A balanced intervention commits equal and opposite changes in the two cyclic pointers. -/
theorem closed_cyclic_kick {n : ℕ} (payload support impulse : ZMod n) :
    (payload + impulse) + (support - impulse) = payload + support := by ring

/-- Rewrite the finite directional current into a mechanical inertia equation.
    c, s are the standing-coin cosine and the sine of the imposed momentum. -/
theorem finite_inertia (c s v : ℝ)
    (measured : v ^ 2 * (1 - c ^ 2 * (1 - s ^ 2)) = c ^ 2 * s ^ 2) :
    c ^ 2 * s ^ 2 * (1 - v ^ 2) = (1 - c ^ 2) * v ^ 2 := by
  linear_combination -measured

/-- When the two nonzero readings exist the active branch determines this ratio. -/
theorem finite_inertia_ratio {c s v : ℝ} (hc : c ≠ 0) (hv : v ≠ 0)
    (measured : v ^ 2 * (1 - c ^ 2 * (1 - s ^ 2)) = c ^ 2 * s ^ 2) :
    s ^ 2 * (1 / v ^ 2 - 1) = (1 - c ^ 2) / c ^ 2 := by
  field_simp
  linear_combination -measured

/-- The scalar mode correction vanishes on the originally sampled characters. -/
theorem unchanged_periodic {a c : ℝ} (hc : c = 1) : a * (1 - c) = 0 := by
  rw [hc]; ring

theorem half_bin_separates (a : ℝ) : a * (1 - (-1 : ℝ)) = 2 * a := by ring

/-- Uniform and single-seam implementations have equivalent calibrated actions. -/
theorem gauge_return {A : Type*} [Group A] (G U v : A) :
    G⁻¹ * ((G * U * G⁻¹) * (G * v)) = U * v := by group

end OPH.MamenasVisser.ClosedImpulse
