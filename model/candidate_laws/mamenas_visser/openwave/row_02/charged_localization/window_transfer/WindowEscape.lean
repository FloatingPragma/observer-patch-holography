import Mathlib

namespace MamenasVisser.WindowEscape

variable {R : Type*} [NormedRing R] [NormOneClass R]

/-- A word of contractions can depart from the reference by at most the
    sum of its single-step errors. No commutation is assumed. -/
theorem power_error (u v : R) (hu : ‖u‖ ≤ 1) (hv : ‖v‖ ≤ 1) (n : ℕ) :
    ‖u ^ n - v ^ n‖ ≤ (n : ℝ) * ‖u - v‖ := by
  induction n with
  | zero => simp
  | succ n ih =>
    have vp : ‖v ^ n‖ ≤ 1 := by
      calc
        _ ≤ ‖v‖ ^ n := norm_pow_le _ _
        _ ≤ 1 ^ n := pow_le_pow_left₀ (norm_nonneg _) hv _
        _ = 1 := one_pow _
    have expand : u ^ (n + 1) - v ^ (n + 1) =
        (u ^ n - v ^ n) * u + v ^ n * (u - v) := by
      rw [pow_succ, pow_succ]
      noncomm_ring
    rw [expand]
    calc
      _ ≤ ‖(u ^ n - v ^ n) * u‖ + ‖v ^ n * (u - v)‖ := norm_add_le _ _
      _ ≤ ‖u ^ n - v ^ n‖ * ‖u‖ + ‖v ^ n‖ * ‖u - v‖ :=
        add_le_add (norm_mul_le _ _) (norm_mul_le _ _)
      _ ≤ ((n : ℝ) * ‖u - v‖) * 1 + 1 * ‖u - v‖ :=
        add_le_add (mul_le_mul ih hu (norm_nonneg _) (by positivity))
          (mul_le_mul_of_nonneg_right vp (norm_nonneg _))
      _ = _ := by push_cast; ring

/-- If the reference gives zero window-to-window amplitude, the entire
    restricted evolution is bounded, simultaneously on every input. -/
theorem window_error (p u v : R) (hp : ‖p‖ ≤ 1) (hu : ‖u‖ ≤ 1)
    (hv : ‖v‖ ≤ 1) (n : ℕ) (escaped : p * v ^ n * p = 0) :
    ‖p * u ^ n * p‖ ≤ (n : ℝ) * ‖u - v‖ := by
  have he : p * (u ^ n - v ^ n) * p = p * u ^ n * p := by
    rw [mul_sub, sub_mul, escaped, sub_zero]
  rw [← he]
  calc
    _ ≤ ‖p * (u ^ n - v ^ n)‖ * ‖p‖ := norm_mul_le _ _
    _ ≤ (‖p‖ * ‖u ^ n - v ^ n‖) * 1 :=
      mul_le_mul (norm_mul_le _ _) hp (norm_nonneg _) (by positivity)
    _ ≤ 1 * ((n : ℝ) * ‖u - v‖) * 1 :=
      mul_le_mul_of_nonneg_right
        (mul_le_mul hp (power_error u v hu hv n) (norm_nonneg _) zero_le_one) zero_le_one
    _ = _ := by ring

end MamenasVisser.WindowEscape
