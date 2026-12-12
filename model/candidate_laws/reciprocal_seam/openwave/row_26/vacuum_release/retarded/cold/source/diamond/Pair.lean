import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra behind the compact-source control in PAIR.md.
The magnetic power estimate itself is an input. -/
namespace ReciprocalSeam.IntervalPair
set_option autoImplicit false

theorem cancel (a b ha hb k m : ℝ)
    (small : a^2 * ha = k * a^2 - m) (large : b^2 * hb = k * b^2 - m) :
    b^2 * hb - a^2 * ha = k * (b^2 - a^2) := by
  rw [small,large]
  ring

/-- Allow the ordinary magnetic pulses at the two radii to differ.
Normalize both slopes by π. This inequality directly bounds the pair numerator. -/
theorem triple (a ha hb p : ℝ) (hsmall : 0 ≤ ha)
    (hlarge : p^2 * hb ≤ 8) :
    p^2 * ((3*a)^2 * hb - a^2 * ha) ≤ 9 * ((3*a)^2 - a^2) := by
  have left := mul_nonneg (sq_nonneg (p*a)) hsmall
  have right := mul_le_mul_of_nonneg_left hlarge (sq_nonneg a)
  linarith only [left,right]

theorem incompatible (a ha hb p : ℝ) (hsmall : 0 ≤ ha) (hlarge : p^2 * hb ≤ 8)
    (positive : 0 < a) (hp : 9 < p^2) :
    (3*a)^2 * hb - a^2 * ha < (3*a)^2 - a^2 := by
  have gap : 0 < (3*a)^2-a^2 := by nlinarith [sq_pos_of_pos positive]
  have bound := triple a ha hb p hsmall hlarge
  have strict := mul_lt_mul_of_pos_right hp gap
  by_contra! h
  have wrong := mul_le_mul_of_nonneg_left h (sq_nonneg p)
  linarith only [bound,strict,wrong]

assert_no_sorry cancel
assert_no_sorry triple
assert_no_sorry incompatible
end ReciprocalSeam.IntervalPair
