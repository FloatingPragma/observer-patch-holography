import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose

/-!
A history includes the detector and every material reference. Each output index
specifies a complete branch, including any unobserved final labels. A recorded
event can combine several such branches. The input may be coherent across loads.
-/

open scoped Matrix

namespace ReciprocalSeam.Row02.Coherent

variable {I J L : Type*} {a : I → ℕ} {b : J → ℕ} {c : L → ℕ}
  {K M : Matrix J I ℂ} {T : Matrix L J ℂ}

/-- Nonzero amplitudes connect equal total loads on the two sides of a history. -/
def Preserves (src : I → ℕ) (dst : J → ℕ) (H : Matrix J I ℂ) : Prop :=
  ∀ j i, dst j ≠ src i → H j i = 0

theorem Preserves.add (hK : Preserves a b K) (hM : Preserves a b M) :
    Preserves a b (K + M) := by
  intro j i h
  rw [Matrix.add_apply, hK j i h, hM j i h, zero_add]

theorem Preserves.smul (hK : Preserves a b K) (z : ℂ) :
    Preserves a b (z • K) := by
  intro j i h
  rw [Matrix.smul_apply, hK j i h, smul_zero]

theorem Preserves.adjoint (hK : Preserves a b K) : Preserves b a Kᴴ := by
  intro i j h
  rw [Matrix.conjTranspose_apply, hK j i (Ne.symm h), star_zero]

theorem Preserves.comp [Fintype J] (hT : Preserves b c T) (hK : Preserves a b K) :
    Preserves a c (T * K) := by
  intro l i h
  rw [Matrix.mul_apply]
  apply Finset.sum_eq_zero
  intro j _
  by_cases e : c l = b j
  · rw [hK j i (fun f => h (e.trans f)), mul_zero]
  · rw [hT l j e, zero_mul]

variable [Fintype I]

/-- A common exposure for each total load factors through the entire history. -/
theorem Preserves.factor (hK : Preserves a b K) (ψ : I → ℂ) (z : ℕ → ℂ) (j : J) :
    (K *ᵥ (fun i => z (a i) * ψ i)) j = z (b j) * (K *ᵥ ψ) j := by
  simp only [Matrix.mulVec, dotProduct, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  by_cases e : b j = a i
  · rw [e, mul_left_comm]
  · rw [hK j i e, zero_mul, zero_mul, mul_zero]

/-- A phase per load leaves every complete branch probability unchanged. -/
theorem Preserves.probability (hK : Preserves a b K) (ψ : I → ℂ) (z : ℕ → ℂ)
    (hz : ∀ n, Complex.normSq (z n) = 1) (j : J) :
    Complex.normSq ((K *ᵥ (fun i => z (a i) * ψ i)) j) =
      Complex.normSq ((K *ᵥ ψ) j) := by
  rw [hK.factor, Complex.normSq_mul, hz, one_mul]

/-- A reader can retain just the record shared by any finite set of branches. -/
theorem Preserves.event (hK : Preserves a b K) (ψ : I → ℂ) (z : ℕ → ℂ)
    (hz : ∀ n, Complex.normSq (z n) = 1) (record : Finset J) :
    (∑ j ∈ record, Complex.normSq ((K *ᵥ (fun i => z (a i) * ψ i)) j)) =
      ∑ j ∈ record, Complex.normSq ((K *ᵥ ψ) j) :=
  Finset.sum_congr rfl (fun j _ => hK.probability ψ z hz j)

end ReciprocalSeam.Row02.Coherent
