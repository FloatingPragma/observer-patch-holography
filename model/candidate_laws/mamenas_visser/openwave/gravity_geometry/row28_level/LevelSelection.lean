import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MamenasVisser.LevelSelection

/-- h is the vacuum rate assigned to the level zero area on a fixed calibration. -/
noncomputable def rate (h : ℝ) (L : ℕ) : ℝ := h / (2 : ℝ)^L

theorem rate_strict (h : ℝ) (pos : 0 < h) : StrictAnti (rate h) := by
  intro a b hlt
  apply div_lt_div_of_pos_left pos (by positivity)
  exact pow_lt_pow_right₀ (by norm_num) hlt

/-- An interval above level 203 and below level 201 tests the whole hierarchy. -/
theorem exactly_level202 (h lo hi : ℝ) (pos : 0 < h)
    (left : hi < rate h 201) (right : rate h 203 < lo)
    (center : lo ≤ rate h 202 ∧ rate h 202 ≤ hi) (k : ℕ) :
    (lo ≤ rate h k ∧ rate h k ≤ hi) ↔ k = 202 := by
  constructor
  · intro hk
    by_contra hn
    obtain hl | hr : k ≤ 201 ∨ 203 ≤ k := by omega
    · have step := (rate_strict h pos).antitone hl
      exact (not_lt_of_ge step) (lt_of_le_of_lt hk.2 left)
    · have step := (rate_strict h pos).antitone hr
      exact (not_lt_of_ge step) (lt_of_lt_of_le right hk.1)
  · rintro rfl
    exact center

/-- If each registered address reports one independent binary parity, count its words. -/
theorem full_binary_words (cells : ℕ) : Fintype.card (Fin cells → Bool) = 2^cells := by simp

theorem programmed_parity_exceeds_area (cells : ℕ) (hc : 0 < cells) :
    (cells : ℝ) * (1.6309682414/4) < Real.log ((Fintype.card (Fin cells → Bool) : ℕ) : ℝ) := by
  rw [full_binary_words]
  push_cast
  rw [Real.log_pow]
  apply mul_lt_mul_of_pos_left _ (by exact_mod_cast hc)
  have estimate := Real.one_sub_inv_le_log_of_pos (show 0 < (2:ℝ) by norm_num)
  norm_num at estimate ⊢
  linarith

/-- All continuations preserving a measured sector word retain the same message. -/
theorem unable_to_rewrite_fixed_sector {X : Type*} (initial : X) (depth : ℕ)
    (history : Fin (depth+1) → X)
    (start : history 0 = initial)
    (held : ∀ i : Fin depth, history i.succ = history i.castSucc) :
    ∀ i, history i = initial := by
  intro i
  induction i using Fin.induction with
  | zero => exact start
  | succ j ih => exact (held j).trans ih

assert_no_sorry rate_strict
assert_no_sorry exactly_level202
assert_no_sorry full_binary_words
assert_no_sorry programmed_parity_exceeds_area
assert_no_sorry unable_to_rewrite_fixed_sector
end MamenasVisser.LevelSelection
