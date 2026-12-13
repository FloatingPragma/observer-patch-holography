import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Complex.BigOperators
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite word algebra used to compare electric means at one receiver.
The reduction to the matrix commutator, the propagation identities and
the preparation domain belong to the operator argument in REMOTE.md. -/

namespace ReciprocalSeam.LocalEnergy.Remote

open scoped BigOperators ComplexConjugate

variable {ι : Type*} [Fintype ι]

/-- Multiply each zero row by its reading and pair opposite entries.
Every pair of unequal readings has zero weight. -/
theorem equal_on_support (d : ι → ℝ) (w : ι → ι → ℝ)
    (symm : ∀ i j, w i j = w j i) (pos : ∀ i j, 0 ≤ w i j)
    (rows : ∀ i, ∑ j, (d i - d j) * w i j = 0) (i j : ι) :
    d i = d j ∨ w i j = 0 := by
  have half : ∑ i, ∑ j, d i * ((d i - d j) * w i j) = 0 := by
    simp_rw [← Finset.mul_sum, rows, mul_zero, Finset.sum_const_zero]
  have full : ∑ i, ∑ j, (d i - d j)^2 * w i j = 0 := by
    calc
      _ = ∑ i, ∑ j, (d i * ((d i - d j) * w i j) +
                       d j * ((d j - d i) * w j i)) := by
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
        rw [symm i j]
        ring
      _ = 0 := by
        simp_rw [Finset.sum_add_distrib]
        rw [half, Finset.sum_comm, half, add_zero]
  have nn (k l : ι) : 0 ≤ (d k - d l)^2 * w k l :=
    mul_nonneg (sq_nonneg _) (pos k l)
  have row := (Finset.sum_eq_zero_iff_of_nonneg
    (fun k _ => Finset.sum_nonneg (fun l _ => nn k l))).mp full i (Finset.mem_univ i)
  have ij := (Finset.sum_eq_zero_iff_of_nonneg
    (fun l _ => nn i l)).mp row j (Finset.mem_univ j)
  simpa [mul_eq_zero, sq_eq_zero_iff, sub_eq_zero] using ij

variable [DecidableEq ι]

/-- For Hermitian B, adding a diagonal C cannot cancel the obstruction
in [C+B,[D,B]]. Here D is real diagonal and C can even be complex. -/
theorem no_cancellation (d : ι → ℝ) (c : ι → ℂ) (B : Matrix ι ι ℂ)
    (herm : ∀ i j, B j i = conj (B i j))
    (h : let D := Matrix.diagonal (fun i => (d i : ℂ))
         let K := D * B - B * D
         (Matrix.diagonal c + B) * K = K * (Matrix.diagonal c + B)) :
    Matrix.diagonal (fun i => (d i : ℂ)) * B =
    B * Matrix.diagonal (fun i => (d i : ℂ)) := by
  let D := Matrix.diagonal (fun i => (d i : ℂ))
  let K := D * B - B * D
  have entry (i j : ι) : K i j = ((d i : ℂ) - (d j : ℂ)) * B i j := by
    simp only [K, D, Matrix.sub_apply, Matrix.diagonal_mul, Matrix.mul_diagonal]
    ring
  have rows (i : ι) : ∑ j, (d i - d j) * Complex.normSq (B i j) = 0 := by
    change (Matrix.diagonal c + B) * K = K * (Matrix.diagonal c + B) at h
    have hh := congrArg (fun M : Matrix ι ι ℂ => M i i) h
    simp only [add_mul, mul_add, Matrix.add_apply, Matrix.diagonal_mul,
      Matrix.mul_diagonal, entry i i, sub_self, zero_mul, mul_zero, zero_add] at hh
    apply Complex.ofReal_injective
    rw [Complex.ofReal_zero, Complex.ofReal_sum]
    calc
      _ = ∑ j, (K i j * B j i - B i j * K j i) * (2 : ℂ)⁻¹ := by
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Complex.ofReal_mul, Complex.ofReal_sub, ← Complex.mul_conj, entry, entry, herm i j]
        ring
      _ = 0 := by
        rw [← Finset.sum_mul, Finset.sum_sub_distrib, ← Matrix.mul_apply,
          ← Matrix.mul_apply, hh, sub_self, zero_mul]
  ext i j
  rw [Matrix.diagonal_mul, Matrix.mul_diagonal]
  rcases equal_on_support d (fun k l => Complex.normSq (B k l))
    (fun k l => by simp only [herm k l, Complex.normSq_conj])
    (fun k l => Complex.normSq_nonneg _) rows i j with e | e
  · rw [e, mul_comm]
  · rw [Complex.normSq_eq_zero.mp e, mul_zero, zero_mul]

assert_no_sorry equal_on_support
assert_no_sorry no_cancellation

end ReciprocalSeam.LocalEnergy.Remote
