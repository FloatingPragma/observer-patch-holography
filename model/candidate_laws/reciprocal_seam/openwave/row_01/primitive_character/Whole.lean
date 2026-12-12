import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two sharp complementary readings are compared with the unsplit parent
and an empty reference. The inputs are real numbers. The equality concerns
one sharp pair, not an ensemble average over pairs. -/

namespace ReciprocalSeam.PrimitiveCharacter

open Real

private theorem sine_zero (k y : ℝ) (hk : 0 < k) :
    sin (π * y / k) = 0 ↔ ∃ n : ℤ, y = k * n := by
  rw [sin_eq_zero_iff]
  constructor
  · rintro ⟨n, hn⟩
    refine ⟨n, mul_left_cancel₀ pi_pos.ne' ?_⟩
    linarith [(eq_div_iff hk.ne').mp hn]
  · rintro ⟨n, rfl⟩
    refine ⟨n, (eq_div_iff hk.ne').mpr ?_⟩
    ring

/-- At angle 2π/k with k > 2 the comparison determines exactly two
residue classes. No sign, size or integrality condition is placed on x. -/
theorem complementary_iff (k x : ℝ) (hk : 2 < k) :
    cos (2 * π * x / k) + cos (2 * π * (1 - x) / k) = 1 + cos (2 * π / k) ↔
      ∃ n : ℤ, x = k * n ∨ x = 1 + k * n := by
  have kp : 0 < k := by linarith
  have hp : 0 < π / k := div_pos pi_pos kp
  have hc : 0 < cos (π / k) := by
    apply cos_pos_of_mem_Ioo
    exact ⟨by linarith [pi_pos],
      (div_lt_div_iff₀ kp (by norm_num : (0 : ℝ) < 2)).mpr
        (mul_lt_mul_of_pos_left hk pi_pos)⟩
  have ref : 1 + cos (2 * π / k) = 2 * cos (π / k) * cos (π / k) := by
    rw [show 2 * π / k = 2 * (π / k) by ring, cos_two_mul]
    ring
  rw [ref, cos_add_cos,
      show (2 * π * x / k + 2 * π * (1 - x) / k) / 2 = π / k by ring,
      mul_right_inj' (mul_pos (by norm_num : (0 : ℝ) < 2) hc).ne',
      ← sub_eq_zero, cos_sub_cos,
      show ((2 * π * x / k - 2 * π * (1 - x) / k) / 2 + π / k) / 2 =
        π * x / k by ring,
      show ((2 * π * x / k - 2 * π * (1 - x) / k) / 2 - π / k) / 2 =
        π * (x - 1) / k by ring,
      mul_eq_zero, mul_eq_zero, sine_zero k x kp, sine_zero k (x - 1) kp]
  constructor
  · rintro ((h | ⟨n, h⟩) | ⟨n, h⟩)
    · norm_num at h
    · exact ⟨n, Or.inl h⟩
    · exact ⟨n, Or.inr (by linarith)⟩
  · rintro ⟨n, h | h⟩
    · exact Or.inl (Or.inr ⟨n, h⟩)
    · exact Or.inr ⟨n, by linarith⟩

/-- The third-turn reading also admits a shift by any whole multiple of three. -/
theorem third_turn_iff (x : ℝ) :
    cos (2 * π * x / 3) + cos (2 * π * (1 - x) / 3) = 1 + cos (2 * π / 3) ↔
      ∃ n : ℤ, x = 3 * n ∨ x = 1 + 3 * n :=
  complementary_iff 3 x (by norm_num)

/-- For integer periods both complementary shares are integers in parent units. -/
theorem whole_shares (k : ℤ) (hk : 2 < k) (x : ℝ)
    (h : cos (2 * π * x / k) + cos (2 * π * (1 - x) / k) = 1 + cos (2 * π / k)) :
    ∃ m : ℤ, x = (m : ℝ) ∧ 1 - x = ((1 - m : ℤ) : ℝ) := by
  obtain ⟨n, h₀ | h₁⟩ := (complementary_iff k x (by exact_mod_cast hk)).mp h
  · refine ⟨k * n, ?_, ?_⟩ <;> push_cast <;> linarith
  · refine ⟨1 + k * n, ?_, ?_⟩ <;> push_cast <;> linarith

end ReciprocalSeam.PrimitiveCharacter

#print axioms ReciprocalSeam.PrimitiveCharacter.complementary_iff
#print axioms ReciprocalSeam.PrimitiveCharacter.third_turn_iff
#print axioms ReciprocalSeam.PrimitiveCharacter.whole_shares
