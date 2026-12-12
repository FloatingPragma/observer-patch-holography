import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace PairedCutoff

/-- Reduction in one normalized endpoint direction. The hidden return h
equals the omitted part of the resolved free propagator at this endpoint. -/
noncomputable def coupling (s h : ℝ) := s / (1 - s*h)

theorem change (s h : ℝ) (d : 0 < 1 - s*h) :
    coupling s h - s = s^2*h/(1 - s*h) := by
  unfold coupling
  field_simp
  ring

/-- Positive return on the even modes magnifies an even deficit. -/
theorem even (s h : ℝ) (hs : 0 ≤ s) (hs' : s ≤ 1) (hp : 0 < h) (hu : h < 1) :
    (1-s)*h ≤ coupling 1 h - coupling s h - (1-s) := by
  have dh : 0 < 1-h := by linarith
  have ds : 0 < 1-s*h := by nlinarith
  have aux : coupling 1 h - coupling s h = (1-s) / ((1-h)*(1-s*h)) := by
    unfold coupling
    rw [one_mul]
    apply (eq_div_iff (mul_pos dh ds).ne').mpr
    rw [sub_mul, ← mul_assoc, div_mul_cancel₀ _ dh.ne', mul_comm (1-h), ← mul_assoc, div_mul_cancel₀ _ ds.ne']
    ring
  rw [aux, le_sub_iff_add_le, le_div_iff₀ (mul_pos dh ds)]
  have pos : 0 ≤ 1-s := by linarith
  have b : (1+h)*((1-h)*(1-s*h)) ≤ 1 := by
    have q := mul_le_mul_of_nonneg_right (show (1+h)*(1-h) ≤ 1 by nlinarith [sq_nonneg h]) ds.le
    nlinarith [mul_nonneg hs hp.le]
  nlinarith [mul_le_mul_of_nonneg_left b pos]

/-- The difference of the two parity shifts is strictly larger at the
coarse cutoff unless the reference duplicates both terminal responses. -/
theorem contrast (s t h j : ℝ) (hs : 0 ≤ s) (hs' : s ≤ 1)
    (hp : 0 < h) (hu : h < 1) (hj : 0 < j) (dt : 0 < 1 - t*j)
    (distinct : s ≠ 1 ∨ t ≠ 0) :
    1 - s + t < coupling 1 h - coupling s h + coupling t j := by
  have he := even s h hs hs' hp hu
  have ho := change t j dt
  have hn : 0 ≤ (1-s)*h := mul_nonneg (by linarith) hp.le
  rcases distinct with a | a
  · have l : 0 < (1-s)*h := mul_pos (sub_pos.mpr (lt_of_le_of_ne hs' a)) hp
    have r := div_nonneg (mul_nonneg (sq_nonneg t) hj.le) dt.le
    linarith
  · have r := div_pos (mul_pos (sq_pos_of_ne_zero a) hj) dt
    linarith

end PairedCutoff
