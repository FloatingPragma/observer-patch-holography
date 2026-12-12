import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Data.Complex.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-!
The premise is a sum of product Gram factors for the input and receiver
indices, as obtained from a finite measure-and-prepare description. The
actual instruments and the statistical inference are separate.
-/
namespace ReciprocalSeam.Receiver

open scoped BigOperators ComplexConjugate

variable {I J R : Type*} [Fintype I] [Fintype J] [Fintype R]

theorem productGram (w : I × J → ℂ) (u : R → I → ℂ) (v : R → J → ℂ)
    (G : I × J → I × J → ℂ)
    (h : ∀ a b, G a b =
      ∑ r, (conj (u r a.1) * u r b.1) * (conj (v r a.2) * v r b.2)) :
    0 ≤ (∑ a, ∑ b, conj (w a) * G a b * w b).re := by
  let t (r : R) (a : I × J) := w a * u r a.1 * v r a.2
  have factor (a b : I × J) : conj (w a) * G a b * w b =
      ∑ r, conj (t r a) * t r b := by
    rw [h, Finset.mul_sum, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro r _
    simp only [t, map_mul]
    ring
  simp_rw [factor]
  have rearrange : (∑ a, ∑ b, ∑ r, conj (t r a) * t r b) =
      ∑ r, conj (∑ a, t r a) * (∑ b, t r b) := by
    simp_rw [map_sum, Finset.sum_mul, Finset.mul_sum]
    conv_rhs => rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro a _
    rw [Finset.sum_comm]
  rw [rearrange, Complex.re_sum]
  apply Finset.sum_nonneg
  intro r _
  simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im, neg_mul, sub_neg_eq_add]
  exact add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)

end ReciprocalSeam.Receiver
