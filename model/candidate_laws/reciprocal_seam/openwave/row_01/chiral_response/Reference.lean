import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-! The two parts of the record carry additive material load. The observer
retains A and either ignores B or conditions on a load-preserving effect
on B. The resulting entry before normalization vanishes across different
local loads. Within each total load all amplitudes may interfere. Mixing
different totals is allowed, coherent superposition across totals is not
assumed. This says nothing about two letters of equal material load. -/

namespace ReciprocalSeam.Reference

variable {A B : Type*} (a : A → ℕ) (b : B → ℕ)

def Fixed (n : ℕ) (ψ : A → B → ℂ) : Prop :=
  ∀ x j, a x + b j ≠ n → ψ x j = 0

/-- A finite word which preserves total load keeps a sharp input or any
coherent combination of inputs of that total in the same sector. -/
theorem word_fixed [Fintype A] [Fintype B] (n : ℕ) (ψ : A → B → ℂ)
    (input : Fixed a b n ψ) (U : A → B → A → B → ℂ)
    (word : ∀ x j y k, a x + b j ≠ a y + b k → U x j y k = 0) :
    Fixed a b n (fun x j => ∑ y, ∑ k, U x j y k * ψ y k) := by
  intro x j different
  refine Finset.sum_eq_zero fun y _ => Finset.sum_eq_zero fun k _ => ?_
  by_cases hy : a y + b k = n
  · rw [word x j y k (by omega), zero_mul]
  · rw [input y k hy, mul_zero]

variable [Fintype B] {n : ℕ} {ψ : A → B → ℂ} {x y : A}

/-- Discarding the reservoir traces the same label in the two histories. -/
theorem reduced_zero (h : Fixed a b n ψ) (different : a x ≠ a y) :
    (∑ j, ψ x j * star (ψ y j)) = 0 := by
  refine Finset.sum_eq_zero fun j _ => ?_
  by_cases hx : a x + b j = n
  · rw [h y j (by omega), star_zero, mul_zero]
  · rw [h x j hx, zero_mul]

/-- A reservoir effect may mix different labels within the same load.
The matrix convention is E k j = ⟨k|E|j⟩. -/
theorem effect_zero (h : Fixed a b n ψ) (different : a x ≠ a y)
    (E : B → B → ℂ) (preserves : ∀ k j, b k ≠ b j → E k j = 0) :
    (∑ j, ∑ k, ψ x j * star (ψ y k) * E k j) = 0 := by
  refine Finset.sum_eq_zero fun j _ => Finset.sum_eq_zero fun k _ => ?_
  by_cases hx : a x + b j = n
  · by_cases hy : a y + b k = n
    · rw [preserves k j (by omega), mul_zero]
    · rw [h y k hy, star_zero, mul_zero, zero_mul]
  · rw [h x j hx, zero_mul, zero_mul]

/-- Every finite classical mixture gives zero with either reader, even
when the total load varies from one preparation to the next. -/
theorem mixture_zero {I : Type*} [Fintype I] (w : I → ℝ) (N : I → ℕ)
    (f : I → A → B → ℂ) (sector : ∀ i, Fixed a b (N i) (f i))
    (different : a x ≠ a y)
    (E : B → B → ℂ) (preserves : ∀ k j, b k ≠ b j → E k j = 0) :
    (∑ i, (w i : ℂ) * ∑ j, f i x j * star (f i y j)) = 0 ∧
    (∑ i, (w i : ℂ) * ∑ j, ∑ k, f i x j * star (f i y k) * E k j) = 0 := by
  constructor
  · refine Finset.sum_eq_zero fun i _ => ?_
    rw [reduced_zero a b (sector i) different, mul_zero]
  · refine Finset.sum_eq_zero fun i _ => ?_
    rw [effect_zero a b (sector i) different E preserves, mul_zero]

end ReciprocalSeam.Reference

#print axioms ReciprocalSeam.Reference.word_fixed
#print axioms ReciprocalSeam.Reference.reduced_zero
#print axioms ReciprocalSeam.Reference.effect_zero
#print axioms ReciprocalSeam.Reference.mixture_zero
