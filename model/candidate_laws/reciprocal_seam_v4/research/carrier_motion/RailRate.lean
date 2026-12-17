import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailRate

/-- In the common eigenbasis a matrix entry with different evolutions
must vanish. The converse requires agreement on every retained entry. -/
theorem common {ι : Type} (u v A : ι → ι → ℂ) :
    (∀ i j, u i j * A i j = v i j * A i j) ↔
      ∀ i j, u i j ≠ v i j → A i j = 0 := by
  constructor
  · intro h i j ne
    exact (mul_eq_zero.mp (show (u i j - v i j) * A i j = 0 by
      rw [sub_mul, h, sub_self])).resolve_left (sub_ne_zero.mpr ne)
  · intro h i j
    by_cases e : u i j = v i j
    · rw [e]
    · rw [h i j e, mul_zero, mul_zero]

/-- A two-mode return with equal component weights is necessary
for orthogonal transfer. The two complex phases have modulus one. -/
theorem fullTransfer (w : ℝ) (a b : ℂ)
    (ha : Complex.normSq a = 1) (hb : Complex.normSq b = 1)
    (zero : (w:ℂ)*a + (1-(w:ℂ))*b = 0) : w = 1/2 := by
  have eq := congrArg Complex.normSq (eq_neg_of_add_eq_zero_left zero)
  rw [Complex.normSq_neg, Complex.normSq_mul, Complex.normSq_mul,
      ha, hb, ← Complex.ofReal_one, ← Complex.ofReal_sub,
      Complex.normSq_ofReal, Complex.normSq_ofReal] at eq
  linarith

/-- Determine the held second hop from two one-visit probabilities. -/
theorem second (p o r a p₂ : ℝ) (odd : 1/2-o = r*p)
    (sine : a = p*(1+r^2)) (next : p₂ = 4*p*(1-a)) :
    p₂ = 1-(2*p-1)^2-(1-2*o)^2 := by
  have h : 1-2*o = 2*(r*p) := by linarith
  rw [next, sine, h]
  ring

assert_no_sorry common
assert_no_sorry fullTransfer
assert_no_sorry second

end ReciprocalSeamV4.RailRate
