import Mathlib.Tactic

namespace OPH.ParticleSearch

/-- A shared squared momentum increment for two measured lines fixes the energy
offset whenever the recoils differ. Both the momentum and the clock unit cancel. -/
theorem shared_recoil_offset (a b da db z scale pSq : ℝ)
    (unit : scale ≠ 0) (recoils : da ≠ db)
    (first : (scale * (a + da + z)) ^ 2 = (scale * (a + z)) ^ 2 + pSq)
    (second : (scale * (b + db + z)) ^ 2 = (scale * (b + z)) ^ 2 + pSq) :
    z = (db * (2 * b + db) - da * (2 * a + da)) / (2 * (da - db)) := by
  have h : scale ^ 2 * (z * (2 * (da - db))) =
      scale ^ 2 * (db * (2 * b + db) - da * (2 * a + da)) := by
    linear_combination first - second
  apply (eq_div_iff (mul_ne_zero (by norm_num) (sub_ne_zero.mpr recoils))).2
  exact mul_left_cancel₀ (pow_ne_zero 2 unit) h

/-- This equivalent form has positive interval factors for a lighter line with
the larger recoil. It is the expression evaluated by the receiver decoder. -/
theorem offset_from_midpoints (a b da db : ℝ) (recoils : da ≠ db) :
    (db * (2 * b + db) - da * (2 * a + da)) / (2 * (da - db)) =
      -(a + da / 2) + db * ((b + db / 2) - (a + da / 2)) / (da - db) := by
  field_simp [sub_ne_zero.mpr recoils]
  ring

end OPH.ParticleSearch
