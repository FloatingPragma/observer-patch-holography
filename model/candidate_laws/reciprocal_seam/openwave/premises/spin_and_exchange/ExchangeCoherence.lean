-- Check from the RER root:
--   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/ExchangeCoherence.lean)
import Mathlib

/-!
# Exchange coherence of two independently prepared stocks under a unit-amplitude swap kernel

Every booked full exchange of the Reciprocal Seam law (`swap_term`) exchanges the two material labels with
amplitude one. On the field-held tree junction against the six-command reference, the exchange arm and the
reference arm end on the same stock and field records exactly when the two labels carry equal charge; that kernel
is the exact enumeration of `exchange.py` in this folder, not a statement of this file. For that kernel the
path-meter coherence of the two arms on a product preparation `ψ ⊗ φ` is

  `c = ∑ x, ∑ y, [q x = q y] · conj (ψ y * φ x) * (ψ x * φ y)`.

This file proves `c = ∑ sectors |⟪φ_q, ψ_q⟫|²`, a sum of squared norms, so `c ≠ -1` for every product
preparation, and `c = 1` for two identical charge −e singles. The theorems concern product preparations and an
abstract unit-amplitude swap kernel restricted to equal charges.
-/

open Finset ComplexConjugate

namespace ReciprocalSeam.ExchangeCoherence

variable {ι : Type*} [Fintype ι]

/-- One charge sector: the plain swap coherence is the squared overlap. -/
theorem swap_coherence (ψ φ : ι → ℂ) :
    (∑ x, ∑ y, conj (ψ y * φ x) * (ψ x * φ y)) =
      ((Complex.normSq (∑ x, conj (φ x) * ψ x) : ℝ) : ℂ) := by
  rw [← Complex.mul_conj, map_sum, Finset.sum_mul_sum]
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
  simp only [map_mul, Complex.conj_conj]
  ring

set_option linter.unnecessarySeqFocus false in
/-- Charge-sector form: the kernel keeps the pairs of equal charge. -/
theorem sector_coherence {κ : Type*} [DecidableEq κ] (q : ι → κ) (ψ φ : ι → ℂ) :
    (∑ x, ∑ y, if q x = q y then conj (ψ y * φ x) * (ψ x * φ y) else 0) =
      ∑ c ∈ Finset.univ.image q,
        ((Complex.normSq (∑ x, if q x = c then conj (φ x) * ψ x else 0) : ℝ) : ℂ) := by
  have key : ∀ c, ((Complex.normSq (∑ x, if q x = c then conj (φ x) * ψ x else 0) : ℝ) : ℂ) =
      ∑ x, ∑ y, if q x = c ∧ q y = c then conj (ψ y * φ x) * (ψ x * φ y) else 0 := by
    intro c
    rw [← Complex.mul_conj, map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
    by_cases hx : q x = c <;> by_cases hy : q y = c <;> simp [hx, hy, map_mul] <;> ring
  set T : ι → ι → ℂ := fun x y => conj (ψ y * φ x) * (ψ x * φ y) with hT
  have step1 : (∑ x, ∑ y, if q x = q y then T x y else 0) =
      ∑ x, ∑ y, ∑ c ∈ Finset.univ.image q, (if q x = c ∧ q y = c then T x y else 0) := by
    refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
    by_cases h : q x = q y
    · rw [if_pos h, Finset.sum_eq_single (q x)]
      · simp [h]
      · intro c _ hc
        have : ¬ (q x = c ∧ q y = c) := fun h' => hc h'.1.symm
        simp [this]
      · intro hnot
        exact absurd (Finset.mem_image_of_mem q (Finset.mem_univ x)) hnot
    · rw [if_neg h]
      refine (Finset.sum_eq_zero fun c _ => ?_).symm
      have : ¬ (q x = c ∧ q y = c) := fun h' => h (h'.1.trans h'.2.symm)
      simp [this]
  have step2 : (∑ x, ∑ y, ∑ c ∈ Finset.univ.image q, (if q x = c ∧ q y = c then T x y else 0)) =
      ∑ c ∈ Finset.univ.image q, ∑ x, ∑ y, (if q x = c ∧ q y = c then T x y else 0) := by
    calc (∑ x, ∑ y, ∑ c ∈ Finset.univ.image q, (if q x = c ∧ q y = c then T x y else 0))
        = ∑ x, ∑ c ∈ Finset.univ.image q, ∑ y, (if q x = c ∧ q y = c then T x y else 0) := by
          refine Finset.sum_congr rfl fun x _ => ?_
          exact Finset.sum_comm
      _ = ∑ c ∈ Finset.univ.image q, ∑ x, ∑ y, (if q x = c ∧ q y = c then T x y else 0) :=
          Finset.sum_comm
  rw [step1, step2]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [key c]

/-- The equal-charge swap kernel never gives `-1` on a product preparation. -/
theorem sector_coherence_ne_neg_one {κ : Type*} [DecidableEq κ] (q : ι → κ) (ψ φ : ι → ℂ) :
    (∑ x, ∑ y, if q x = q y then conj (ψ y * φ x) * (ψ x * φ y) else 0) ≠ -1 := by
  rw [sector_coherence]
  intro h
  have hre := congrArg Complex.re h
  rw [Complex.re_sum] at hre
  simp only [Complex.ofReal_re, Complex.neg_re, Complex.one_re] at hre
  have : 0 ≤ ∑ c ∈ Finset.univ.image q,
      Complex.normSq (∑ x, if q x = c then conj (φ x) * ψ x else 0) :=
    Finset.sum_nonneg fun c _ => Complex.normSq_nonneg _
  linarith

/-- Identical charge −e singles: the charge −e single (load one) line is one-dimensional, so
`ψ = φ = δ_lower` and the coherence is exactly one. -/
theorem identical_lower [DecidableEq ι] (lower : ι) {κ : Type*} [DecidableEq κ] (q : ι → κ) :
    (∑ x, ∑ y, if q x = q y then
        conj ((Pi.single lower (1 : ℂ) : ι → ℂ) y * (Pi.single lower (1 : ℂ) : ι → ℂ) x) *
          ((Pi.single lower (1 : ℂ) : ι → ℂ) x * (Pi.single lower (1 : ℂ) : ι → ℂ) y) else 0) = 1 := by
  rw [Finset.sum_eq_single lower, Finset.sum_eq_single lower]
  · simp
  · intro y _ hy; simp [hy]
  · simp
  · intro x _ hx
    refine Finset.sum_eq_zero fun y _ => ?_
    simp [Pi.single_apply, hx]
  · simp

end ReciprocalSeam.ExchangeCoherence

#print axioms ReciprocalSeam.ExchangeCoherence.swap_coherence
#print axioms ReciprocalSeam.ExchangeCoherence.sector_coherence
#print axioms ReciprocalSeam.ExchangeCoherence.sector_coherence_ne_neg_one
#print axioms ReciprocalSeam.ExchangeCoherence.identical_lower
