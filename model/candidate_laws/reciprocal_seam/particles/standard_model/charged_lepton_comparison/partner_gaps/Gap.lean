import Mathlib.Tactic

/-! A diagonal difference of two generators that preserve a common space.
The charged and neutral coordinates refer to the same readout after reversing
the neutral labels. No nondegeneracy of either generator is needed. -/

namespace ReciprocalSeam.PartnerGaps

variable {K ι : Type*} [Field K]

/-- Pointwise work difference in the word basis. -/
def diagonal (d : ι → K) (v : ι → K) : ι → K := fun i => d i * v i

/-- Isolate the shell of any occupied word i. Given a finite cover of the
other shells, eliminate one coordinate a at a time by D - d(a)I. Throughout
this argument the retained i coefficient is nonzero. -/
theorem isolate_shell (V : Submodule K (ι → K)) (d : ι → K)
    (stable : ∀ v ∈ V, diagonal d v ∈ V) (i : ι)
    (s : Finset ι) (v : ι → K) (hv : v ∈ V) (hi : v i ≠ 0)
    (cover : ∀ j, d j ≠ d i → v j ≠ 0 → j ∈ s) :
    ∃ w ∈ V, w i ≠ 0 ∧ ∀ j, w j ≠ 0 → d j = d i := by
  classical
  induction s using Finset.induction_on generalizing v with
  | empty =>
    refine ⟨v, hv, hi, ?_⟩
    intro j hj
    by_contra hd
    exact Finset.notMem_empty j (cover j hd hj)
  | @insert a s _ ih =>
    by_cases ha : d a = d i
    · refine ih v hv hi ?_
      intro j hj hne
      rcases Finset.mem_insert.mp (cover j hj hne) with rfl | hs
      · exact (hj ha).elim
      · exact hs
    let w := diagonal d v - d a • v
    have hw : w ∈ V := V.sub_mem (stable v hv) (V.smul_mem _ hv)
    have eval (j : ι) : w j = (d j - d a) * v j := by
      simp [w, diagonal, sub_mul]
    refine ih w hw ?_ ?_
    · rw [eval]
      exact mul_ne_zero (sub_ne_zero.mpr (Ne.symm ha)) hi
    · intro j hj hne
      rw [eval] at hne
      have hvj : v j ≠ 0 := right_ne_zero_of_mul hne
      rcases Finset.mem_insert.mp (cover j hj hvj) with rfl | hs
      · simp at hne
      · exact hs

section Finite

variable [Fintype ι]

/-- If a nonzero pure vector on a single shell forces the shell value β,
then restriction to every invariant pure space is exactly β times identity.
The input space can contain arbitrary coherent combinations of words. -/
theorem scalar_on_invariant (V : Submodule K (ι → K)) (d : ι → K) (β : K)
    (pure : (ι → K) → Prop) (allPure : ∀ v ∈ V, pure v)
    (unique : ∀ (μ : K) (v : ι → K), pure v → v ≠ 0 →
      (∀ i, v i ≠ 0 → d i = μ) → μ = β)
    (stable : ∀ v ∈ V, diagonal d v ∈ V) (v : ι → K) (hv : v ∈ V) :
    diagonal d v = β • v := by
  funext i
  change d i * v i = β * v i
  by_cases hi : v i = 0
  · simp [hi]
  obtain ⟨w, hw, hwi, only⟩ :=
    isolate_shell V d stable i Finset.univ v hv hi (fun j _ _ => Finset.mem_univ j)
  have hn : w ≠ 0 := fun h => hwi (congrFun h i)
  rw [unique (d i) w (allPure w hw) hn only]

/-- Both charged and reversed neutral generators preserve the *same* space.
If their difference is diagonal, the shell test applies to it automatically. -/
theorem common_shift (V : Submodule K (ι → K)) (d : ι → K) (β : K)
    (pure : (ι → K) → Prop) (allPure : ∀ v ∈ V, pure v)
    (unique : ∀ (μ : K) (v : ι → K), pure v → v ≠ 0 →
      (∀ i, v i ≠ 0 → d i = μ) → μ = β)
    (charged neutral : (ι → K) → (ι → K))
    (hc : ∀ v ∈ V, charged v ∈ V) (hn : ∀ v ∈ V, neutral v ∈ V)
    (diff : ∀ v ∈ V, charged v - neutral v = diagonal d v)
    (v : ι → K) (hv : v ∈ V) :
    charged v = β • v + neutral v := by
  have stable : ∀ w ∈ V, diagonal d w ∈ V := by
    intro w hw
    rw [← diff w hw]
    exact V.sub_mem (hc w hw) (hn w hw)
  apply sub_eq_iff_eq_add.mp
  rw [diff v hv]
  exact scalar_on_invariant V d β pure allPure unique stable v hv

end Finite

/-- In particular the two instruments have exactly the same stationary
directions on this space, and every matched energy has the same shift. -/
theorem shifted_line (charged neutral : (ι → K) → (ι → K)) (v : ι → K)
    (β E : K) (shift : charged v = β • v + neutral v) :
    charged v = (β + E) • v ↔ neutral v = E • v := by
  rw [shift, add_smul, add_right_inj]

/-- Fix one output word after lowering. Each block contributes the sum of
its incoming amplitudes. All additions from the same block have the same
work increment. At most one block can land in the given shell, so zero
total lowering forces every separate block contribution to vanish. -/
theorem separated_lowering {α : Type*} [Fintype α] (weight : α → K)
    (distinct : Function.Injective weight) (incoming : α → K) (base μ : K)
    (down : ∑ a, incoming a = 0)
    (shell : ∀ a, incoming a ≠ 0 → base + weight a = μ) (a : α) :
    incoming a = 0 := by
  classical
  by_contra ha
  have one : ∑ b, incoming b = incoming a := by
    apply Finset.sum_eq_single a
    · intro b _ hba
      by_contra hb
      exact hba (distinct (add_left_cancel ((shell b hb).trans (shell a ha).symm)))
    · simp
  exact ha (one.symm.trans down)

/-- Apply the incidence commutator in squared norms on a nonzero
block slice, after fixing all the outside bits. The incidence identity
is a distinct hypothesis, tested on the blocks in the finite replay. -/
theorem block_balance (m j : ℕ) (mass down up : ℝ) (positive : 0 < mass)
    (nonneg : 0 ≤ up) (lost : down = 0)
    (incidence : down - up = (2 * (j : ℝ) - (m : ℝ)) * mass) : 2 * j ≤ m := by
  have h : 2 * (j : ℝ) - (m : ℝ) ≤ 0 := by
    by_contra! hgt
    have pos := mul_pos hgt positive
    linarith
  exact_mod_cast (sub_nonpos.mp h)

/-- The local balance inequalities force each block to contain exactly
floor(size/2) uppers. There is just one spare lower in total. -/
theorem exact_counts {α : Type*} [Fintype α] (size count : α → ℕ) (k : ℕ)
    (total : ∑ a, size a = 2 * k + 1) (uppers : ∑ a, count a = k)
    (balance : ∀ a, 2 * count a ≤ size a) (a : α) :
    count a = size a / 2 := by
  classical
  have rest : ∑ j ∈ Finset.univ.erase a, 2 * count j ≤
      ∑ j ∈ Finset.univ.erase a, size j :=
    Finset.sum_le_sum (fun j _ => balance j)
  rw [← Finset.mul_sum] at rest
  have hc := Finset.sum_erase_add _ count (Finset.mem_univ a)
  have hs := Finset.sum_erase_add _ size (Finset.mem_univ a)
  have ha := balance a
  omega

/-- For a difference affine in the upper counts, the block balance
conclusion of weak lowering suffices for the pure-shell premise above. -/
theorem balanced_shell {α : Type*} [Fintype α] (size : α → ℕ)
    (count : ι → α → ℕ) (k : ℕ) (total : ∑ a, size a = 2 * k + 1)
    (uppers : ∀ i, ∑ a, count i a = k)
    (d : ι → K) (c : K) (weight : α → K)
    (affine : ∀ i, d i = c + ∑ a, (count i a : K) * weight a)
    (μ : K) (v : ι → K) (hv : v ≠ 0)
    (shell : ∀ i, v i ≠ 0 → d i = μ)
    (balance : ∀ i, v i ≠ 0 → ∀ a, 2 * count i a ≤ size a) :
    μ = c + ∑ a, ((size a / 2 : ℕ) : K) * weight a := by
  obtain ⟨i,hi⟩ := Function.ne_iff.mp hv
  have counts := exact_counts size (count i) k total (uppers i) (balance i hi)
  rw [← shell i hi, affine i]
  simp_rw [counts]

end ReciprocalSeam.PartnerGaps
