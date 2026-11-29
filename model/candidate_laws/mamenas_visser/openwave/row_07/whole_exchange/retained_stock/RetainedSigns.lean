import Mathlib

namespace MamenasVisser.RetainedExchange

/-- A full-register involution acts with its parity on its actual measured branch. -/
theorem projected_parity {V : Type*} [AddCommGroup V] [Module ℝ V]
    (F : V →ₗ[ℝ] V) (v : V) (s : ℝ) (hs : s * s = 1) (hF : F (F v) = v) :
    F ((1/2 : ℝ) • (v + s • F v)) = s • ((1/2 : ℝ) • (v + s • F v)) := by
  simp only [map_smul, map_add, hF, smul_add, smul_smul]
  have h : s * ((1 / 2) * s) = (1 / 2 : ℝ) := by nlinarith
  rw [h]
  rw [mul_comm s (1/2), add_comm]

/-- A unit phase on a distinct classical path leaves its full terminal weight invariant. -/
theorem recorded_path_phase (z a : ℂ) (hz : z * star z = 1) :
    (z * a) * star (z * a) = a * star a := by
  rw [star_mul]
  calc
    z * a * (star a * star z) = (z * star z) * (a * star a) := by ring
    _ = _ := by rw [hz, one_mul]

theorem three_retained_moves : ((1/4 : ℚ) + 1/4) ^ 3 = 1/8 := by norm_num

end MamenasVisser.RetainedExchange
