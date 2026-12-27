import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Expectations belong to observers

WHAT IS READ.  The branches `γ` of a network of instruments, a finite type `Γ`.  Each branch leaves
an unnormalised state, a complex `n × n` matrix `ρ γ`.  Observer `i` keeps the record `r γ` on
branch `γ`.  As in the paper, the weight of a record `h` is
`p(h) = ∑_{r γ = h} Tr ρ_γ` (`weight`), and the expectation of a matrix `B` for an observer that
keeps the record `h` is `ω_h(B) = p(h)⁻¹ ∑_{r γ = h} Tr (ρ_γ B)` (`expect`).

WHAT IS ASSUMED.  Every `ρ γ` is positive semidefinite.  For the average, observer `j` keeps a
finer record: `r_i γ = f (r_j γ)` on every branch, for a function `f` of records.  Completeness of
the instruments is not used.

WHAT IS PROVED (Proposition "Expectations belong to observers, records to all", part (a), of the
consensus paper).
* `expect_state`: if `p(h) ≠ 0`, the expectation `ω_h` is a state: it is linear, it gives `1` on
  the identity, and it is nonnegative on every `Bᴴ B`.
* `expect_average`: the expectation of observer `i` for record `h` is the sum of the expectations
  of observer `j` over the finer records `h'` with `f h' = h`, weighted by `p_j(h') / p_i(h)`.  A
  finer record of weight zero contributes nothing; its branches leave the zero matrix
  (`branchSum_eq_zero`).
* `weights_add_up`: if `p_i(h) ≠ 0`, these weights add up to one, so the sum is an average.

Part (b) of the proposition (the unitary between two cyclic representations) is in
`EventAlgebra/SharedAlgebraUnitary.lean`.
-/

namespace OPH.ObserverExpectations

open Matrix
open scoped ComplexOrder

variable {n Γ : Type*} [Fintype n] [Fintype Γ]

section Defs

variable {R : Type*} [DecidableEq R]

/-- The sum of a branch quantity `X γ` over the branches on which the observer keeps the record
`h`. -/
noncomputable def branchSum (r : Γ → R) (h : R) (X : Γ → ℂ) : ℂ :=
  ∑ γ ∈ Finset.univ.filter (fun γ => r γ = h), X γ

/-- `p(h)`: the weight of the record `h`, the total trace of the branches on which it is kept. -/
noncomputable def weight (ρ : Γ → Matrix n n ℂ) (r : Γ → R) (h : R) : ℂ :=
  branchSum r h (fun γ => (ρ γ).trace)

/-- `ω_h(B)`: the expectation of `B` for an observer that keeps the record `h`. -/
noncomputable def expect (ρ : Γ → Matrix n n ℂ) (r : Γ → R) (h : R) (B : Matrix n n ℂ) : ℂ :=
  (weight ρ r h)⁻¹ * branchSum r h (fun γ => (ρ γ * B).trace)

end Defs

/-- A positive semidefinite `ρ` gives a nonnegative `Tr (ρ Bᴴ B)`. -/
theorem trace_mul_nonneg {ρ : Matrix n n ℂ} (hρ : ρ.PosSemidef) (B : Matrix n n ℂ) :
    0 ≤ (ρ * (Bᴴ * B)).trace := by
  have e : (ρ * (Bᴴ * B)).trace = (B * ρ * Bᴴ).trace := by
    rw [← Matrix.mul_assoc, Matrix.trace_mul_comm (ρ * Bᴴ) B, Matrix.mul_assoc]
  rw [e]
  exact (hρ.mul_mul_conjTranspose_same B).trace_nonneg

section State

variable {R : Type*} [DecidableEq R]

/-- Weights are nonnegative. -/
theorem weight_nonneg {ρ : Γ → Matrix n n ℂ} (hρ : ∀ γ, (ρ γ).PosSemidef) (r : Γ → R) (h : R) :
    0 ≤ weight ρ r h :=
  Finset.sum_nonneg fun γ _ => (hρ γ).trace_nonneg

/-- **An observer's expectation is a state.**  If the record `h` has nonzero weight, the
expectation of an observer that keeps it is linear, gives `1` on the identity and is nonnegative on
every `Bᴴ B`. -/
theorem expect_state [DecidableEq n] {ρ : Γ → Matrix n n ℂ} (hρ : ∀ γ, (ρ γ).PosSemidef)
    (r : Γ → R) (h : R)
    (hp : weight ρ r h ≠ 0) :
    expect ρ r h 1 = 1 ∧ (∀ B, 0 ≤ expect ρ r h (Bᴴ * B)) ∧
      (∀ B C, expect ρ r h (B + C) = expect ρ r h B + expect ρ r h C) ∧
      (∀ (c : ℂ) B, expect ρ r h (c • B) = c * expect ρ r h B) := by
  refine ⟨?_, fun B => ?_, fun B C => ?_, fun c B => ?_⟩
  · simp only [expect, Matrix.mul_one]
    exact inv_mul_cancel₀ hp
  · have hw : 0 < weight ρ r h := lt_of_le_of_ne (weight_nonneg hρ r h) (Ne.symm hp)
    exact mul_nonneg (RCLike.inv_pos_of_pos hw).le
      (Finset.sum_nonneg fun γ _ => trace_mul_nonneg (hρ γ) B)
  · simp only [expect, branchSum, Matrix.trace_add, Finset.sum_add_distrib, mul_add]
  · simp only [expect, branchSum, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul]
    rw [← Finset.mul_sum]
    ring

end State

section Average

variable {R S : Type*} [DecidableEq R] [DecidableEq S]

/-- The branches on which observer `i` keeps `h` split by the finer record `h'` of observer `j`. -/
theorem branchSum_fiber (ri : Γ → R) (rj : Γ → S) (f : S → R) (hf : ∀ γ, ri γ = f (rj γ))
    (h : R) (X : Γ → ℂ) :
    branchSum ri h X =
      ∑ h' ∈ (Finset.univ.image rj).filter (fun h' => f h' = h), branchSum rj h' X := by
  have hmaps : ∀ γ ∈ Finset.univ.filter (fun γ => ri γ = h),
      rj γ ∈ (Finset.univ.image rj).filter (fun h' => f h' = h) := by
    intro γ hγ
    have e : ri γ = h := (Finset.mem_filter.mp hγ).2
    simp only [Finset.mem_filter, Finset.mem_image, Finset.mem_univ, true_and]
    exact ⟨⟨γ, rfl⟩, by rw [← hf]; exact e⟩
  unfold branchSum
  rw [← Finset.sum_fiberwise_of_maps_to hmaps]
  refine Finset.sum_congr rfl fun h' hh' => ?_
  have e : f h' = h := (Finset.mem_filter.mp hh').2
  rw [Finset.filter_filter]
  refine Finset.sum_congr ?_ fun _ _ => rfl
  ext γ
  simp only [Finset.mem_filter, Finset.mem_univ, true_and]
  constructor
  · exact fun hγ => hγ.2
  · intro hγ
    exact ⟨by rw [hf, hγ, e], hγ⟩

/-- A record of weight zero is kept only on branches that leave the zero matrix, so it contributes
nothing to any expectation. -/
theorem branchSum_eq_zero {ρ : Γ → Matrix n n ℂ} (hρ : ∀ γ, (ρ γ).PosSemidef) (r : Γ → S)
    (h' : S) (hw : weight ρ r h' = 0) (B : Matrix n n ℂ) :
    branchSum r h' (fun γ => (ρ γ * B).trace) = 0 := by
  unfold weight branchSum at hw
  have hz := (Finset.sum_eq_zero_iff_of_nonneg (fun γ _ => (hρ γ).trace_nonneg)).mp hw
  refine Finset.sum_eq_zero fun γ hγ => ?_
  rw [((hρ γ).trace_eq_zero_iff).mp (hz γ hγ), Matrix.zero_mul, Matrix.trace_zero]

/-- **Forgetting a record averages the expectation.**  If observer `j` keeps a finer record, so
that `r_i = f ∘ r_j`, the expectation of observer `i` for the record `h` is the sum of the
expectations of observer `j` over the finer records `h'` with `f h' = h`, weighted by
`p_j(h') / p_i(h)`. -/
theorem expect_average {ρ : Γ → Matrix n n ℂ} (hρ : ∀ γ, (ρ γ).PosSemidef) (ri : Γ → R)
    (rj : Γ → S) (f : S → R) (hf : ∀ γ, ri γ = f (rj γ)) (h : R) (B : Matrix n n ℂ) :
    expect ρ ri h B = ∑ h' ∈ (Finset.univ.image rj).filter (fun h' => f h' = h),
      weight ρ rj h' / weight ρ ri h * expect ρ rj h' B := by
  unfold expect
  rw [branchSum_fiber ri rj f hf h, Finset.mul_sum]
  refine Finset.sum_congr rfl fun h' _ => ?_
  by_cases hw : weight ρ rj h' = 0
  · rw [branchSum_eq_zero hρ rj h' hw B, hw]
    simp
  · have hc : weight ρ rj h' * (weight ρ rj h')⁻¹ = 1 := mul_inv_cancel₀ hw
    rw [div_eq_mul_inv]
    linear_combination
      (-(weight ρ ri h)⁻¹ * branchSum rj h' (fun γ => (ρ γ * B).trace)) * hc

/-- **The weights add up to one.**  If `p_i(h) ≠ 0`, the weights `p_j(h') / p_i(h)` of the finer
records `h'` with `f h' = h` add up to one. -/
theorem weights_add_up (ρ : Γ → Matrix n n ℂ) (ri : Γ → R) (rj : Γ → S) (f : S → R)
    (hf : ∀ γ, ri γ = f (rj γ)) (h : R) (hp : weight ρ ri h ≠ 0) :
    ∑ h' ∈ (Finset.univ.image rj).filter (fun h' => f h' = h),
      weight ρ rj h' / weight ρ ri h = 1 := by
  rw [← Finset.sum_div]
  have e : weight ρ ri h = ∑ h' ∈ (Finset.univ.image rj).filter (fun h' => f h' = h),
      weight ρ rj h' := branchSum_fiber ri rj f hf h _
  rw [← e, div_self hp]

end Average

end OPH.ObserverExpectations

assert_no_sorry OPH.ObserverExpectations.expect_state
assert_no_sorry OPH.ObserverExpectations.branchSum_eq_zero
assert_no_sorry OPH.ObserverExpectations.expect_average
assert_no_sorry OPH.ObserverExpectations.weights_add_up

#print axioms OPH.ObserverExpectations.expect_state
#print axioms OPH.ObserverExpectations.branchSum_eq_zero
#print axioms OPH.ObserverExpectations.expect_average
#print axioms OPH.ObserverExpectations.weights_add_up
