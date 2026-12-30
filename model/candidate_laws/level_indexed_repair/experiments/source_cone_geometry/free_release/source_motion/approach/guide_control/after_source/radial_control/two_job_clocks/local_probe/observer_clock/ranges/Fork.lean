import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace OPH.MeteredFork

/-- The four causal enclosures on Y's phase-three clock bound the two arms'
timing products. Each duration is a difference on a single copy of Y. -/
theorem phase_three (d₁ v₁ d₀ v₀ : ℝ)
    (hd : 0 ≤ d₁) (hd₁ : d₁ ≤ 17) (hv₁ : v₁ ≤ 3)
    (hd₀ : 2 ≤ d₀) (hv₀ : 2 ≤ v₀) :
    4 * (d₁ * v₁) ≤ 51 * (d₀ * v₀) := by
  have upper : d₁ * v₁ ≤ 17 * 3 :=
    (mul_le_mul_of_nonneg_left hv₁ hd).trans
      (mul_le_mul_of_nonneg_right hd₁ (by norm_num))
  have lower : (2 : ℝ) * 2 ≤ d₀ * v₀ :=
    (mul_le_mul_of_nonneg_left hv₀ (by norm_num : (0 : ℝ) ≤ 2)).trans
      (mul_le_mul_of_nonneg_right hd₀ (by linarith))
  linarith only [upper, lower]

/-- After normalizing the zero-job sign to (-1,t), the one-job sign bounds t
from below by the measured slope s. The two-job sign needs a positive margin. -/
theorem necessary_margin (f x y s t ratio cap : ℝ)
    (hs : s ≤ t) (hy : 0 ≤ y) (hr : 0 ≤ ratio) (hc : ratio ≤ cap)
    (two : f < ratio * (x - t * y)) :
    f < cap * max 0 (x - s * y) := by
  have shift : x - t * y ≤ x - s * y :=
    sub_le_sub_left (mul_le_mul_of_nonneg_right hs hy) x
  have first := mul_le_mul_of_nonneg_left (shift.trans (le_max_right 0 _)) hr
  have last := mul_le_mul_of_nonneg_right hc (le_max_left 0 (x - s * y))
  exact two.trans_le (first.trans last)

/-- The range reader bounds the largest possible allowance on each survey. -/
theorem exclude_common_direction (f x y s ratio cap : ℝ)
    (hy : 0 ≤ y) (hr : 0 ≤ ratio) (hc : ratio ≤ cap)
    (certificate : cap * max 0 (x - s * y) ≤ f) :
    ¬ ∃ t : ℝ, s ≤ t ∧ f < ratio * (x - t * y) := by
  rintro ⟨t, hs, two⟩
  exact (not_lt_of_ge certificate) (necessary_margin f x y s t ratio cap hs hy hr hc two)

assert_no_sorry phase_three
assert_no_sorry necessary_margin
assert_no_sorry exclude_common_direction

end OPH.MeteredFork
