import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring

/-!
# Fresh production in matched proper-time windows

Input: a comoving observer identifies the same comoving region, covers it
completely in each equal-duration proper-time window and counts fresh events
with the same positive production density per proper volume and proper time.
The proposed branch has scale factor proportional to exp (H * τ). Translating
the whole window by Δ multiplies each spatial volume element by exp (3 H Δ).
The common time integral over the window, the density, the initial scale
and the comoving volume are absorbed into the same positive factor b.
These are assumptions on expected counts or exactly calibrated weights.
A noisy finite sample would require a separate uncertainty calculation.

The proper duration is held fixed. There is no extra scale factor from
a changing duration. A fixed conformal-time window is a different experiment.
A catalogue of first arrivals from a single preparation is not a measurement
of fresh production. No identification of a journal version, modular
parameter or booked exposure with proper time is proved here.

The range comparison assumes proper spatial distances between the same
comoving endpoints on the same proper-time slices. It concerns neither
the range of a newly received address nor an uncorrected return delay.
-/

namespace ReciprocalSeam.Production

open Real

variable {H b τ Δ n₀ n₁ n₂ R r₀ r₁ r₂ : ℝ}

/-- The opening gain and the arbitrary proper-time origin cancel. -/
theorem count_ratio (hb : 0 < b) (first : n₀ = b * exp (3 * H * τ))
    (next : n₁ = b * exp (3 * H * (τ + Δ))) :
    n₁ / n₀ = exp (3 * H * Δ) := by
  rw [first, next, mul_add, exp_add]
  apply (div_eq_iff (mul_pos hb (exp_pos _)).ne').2
  ring

/-- Repeating a fixed comoving separation uses one power of the scale. -/
theorem range_ratio (hR : 0 < R) (first : r₀ = R * exp (H * τ))
    (next : r₁ = R * exp (H * (τ + Δ))) :
    r₁ / r₀ = exp (H * Δ) := by
  rw [first, next, mul_add, exp_add]
  apply (div_eq_iff (mul_pos hR (exp_pos _)).ne').2
  ring

/-- The matched proper-time count ratio is the cube of the range ratio. -/
theorem proper_window_cube (hb : 0 < b) (hR : 0 < R)
    (first : n₀ = b * exp (3 * H * τ)) (next : n₁ = b * exp (3 * H * (τ + Δ)))
    (near : r₀ = R * exp (H * τ)) (far : r₁ = R * exp (H * (τ + Δ))) :
    n₁ / n₀ = (r₁ / r₀)^3 := by
  rw [count_ratio hb first next, range_ratio hR near far,
    show 3 * H * Δ = H * Δ + H * Δ + H * Δ by ring, exp_add, exp_add]
  ring

/-- A calibrated positive separation between successive window starts
determines the rate on this branch. -/
theorem rate (hb : 0 < b) (hd : 0 < Δ)
    (first : n₀ = b * exp (3 * H * τ)) (next : n₁ = b * exp (3 * H * (τ + Δ))) :
    log (n₁ / n₀) / (3 * Δ) = H := by
  rw [count_ratio hb first next, log_exp]
  apply (div_eq_iff (mul_pos (by norm_num : (0:ℝ) < 3) hd).ne').2
  ring

/-- Different choices of the common normalization and the origin cannot
hide a rate change at the same measured proper-time separation. -/
theorem unique_rate {K c s : ℝ} (hb : 0 < b) (hc : 0 < c) (hd : 0 < Δ)
    (a : n₀ = b * exp (3 * H * τ)) (a' : n₁ = b * exp (3 * H * (τ + Δ)))
    (z : n₀ = c * exp (3 * K * s)) (z' : n₁ = c * exp (3 * K * (s + Δ))) :
    H = K :=
  (rate hb hd a a').symm.trans (rate hc hd z z')

/-- Increasing matched counts exclude every static or contracting
member of the assumed family. -/
theorem growth_iff (hb : 0 < b) (hd : 0 < Δ)
    (first : n₀ = b * exp (3 * H * τ)) (next : n₁ = b * exp (3 * H * (τ + Δ))) :
    n₀ < n₁ ↔ 0 < H := by
  have pos : 0 < n₀ := first.symm ▸ mul_pos hb (exp_pos _)
  rw [← one_lt_div pos, count_ratio hb first next, one_lt_exp_iff,
    mul_pos_iff_of_pos_right hd, mul_pos_iff_of_pos_left (by norm_num : (0:ℝ) < 3)]

/-- Held third measurement, without fitting the rate or the common gain. -/
theorem held_count (hb : 0 < b) (first : n₀ = b * exp (3 * H * τ))
    (next : n₁ = b * exp (3 * H * (τ + Δ)))
    (held : n₂ = b * exp (3 * H * (τ + Δ + Δ))) :
    n₂ / n₁ = n₁ / n₀ :=
  (count_ratio hb next held).trans (count_ratio hb first next).symm

/-- On an expanding branch the second of two equally timed range
increases is strictly larger. The magnitude is also fixed. -/
theorem range_second_difference (hR : 0 < R) (hd : 0 < Δ) (hH : 0 < H)
    (first : r₀ = R * exp (H * τ)) (next : r₁ = R * exp (H * (τ + Δ)))
    (held : r₂ = R * exp (H * (τ + Δ + Δ))) :
    r₂ - 2 * r₁ + r₀ = r₀ * (exp (H * Δ) - 1)^2 ∧
      0 < r₂ - 2 * r₁ + r₀ := by
  have law : r₂ - 2 * r₁ + r₀ = r₀ * (exp (H * Δ) - 1)^2 := by
    rw [first, next, held, mul_add H (τ + Δ), mul_add H τ, exp_add, exp_add]
    ring
  refine ⟨law, ?_⟩
  rw [law, first]
  exact mul_pos (mul_pos hR (exp_pos _))
    (sq_pos_of_pos (sub_pos.mpr (one_lt_exp_iff.mpr (mul_pos hH hd))))

end ReciprocalSeam.Production
