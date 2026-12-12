import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.BigOperators

/-! A complete local-state consequence of a certain one-dimensional stock read.

`amplitude` is a finite purification; the reference index may include a Kraus
branch, a neighbour, the collar and any retained external register. A zero
complement weight forces every amplitude outside the selected stock line to
vanish. The joint kernel therefore factors and the reduced stock has its
rank-one projector. Normalization and the Born pairing are explicit premises.

This is the finite quantum implication. The native strict-descent selector
and the complete load/charge meter establish its hypotheses for a heralded
charged single. An unread pair does not meet the certainty premise. -/

set_option autoImplicit false

namespace ReciprocalSeam.RankOnePersistence

open scoped BigOperators

variable {n r s : Nat}

def outsideWeight (tag : Fin n) (amplitude : Fin n → Fin r → ℂ) : ℝ :=
  ∑ i ∈ Finset.univ.erase tag, ∑ a, Complex.normSq (amplitude i a)

/-- Positivity prevents cancellation between the discarded stock lines. -/
theorem zero_outside_amplitudes (tag : Fin n) (amplitude : Fin n → Fin r → ℂ)
    (certain : outsideWeight tag amplitude = 0) :
    ∀ i, i ≠ tag → ∀ a, amplitude i a = 0 := by
  intro i different a
  have outer := (Finset.sum_eq_zero_iff_of_nonneg
    (fun j (_ : j ∈ Finset.univ.erase tag) =>
      Finset.sum_nonneg (fun b (_ : b ∈ Finset.univ) =>
        Complex.normSq_nonneg (amplitude j b)))).mp certain
  have rowzero := outer i (Finset.mem_erase.mpr ⟨different, Finset.mem_univ i⟩)
  have inner := (Finset.sum_eq_zero_iff_of_nonneg
    (fun b (_ : b ∈ Finset.univ) => Complex.normSq_nonneg (amplitude i b))).mp rowzero
  exact Complex.normSq_eq_zero.mp (inner a (Finset.mem_univ a))

def localDensity (amplitude : Fin n → Fin r → ℂ) (i j : Fin n) : ℂ :=
  ∑ a, amplitude i a * star (amplitude j a)

def stockProjector (tag i j : Fin n) : ℂ :=
  if i = tag ∧ j = tag then 1 else 0

/-- The reference can be arbitrary. Certainty makes the selected stock
factor from it at the level of every joint density-matrix entry. -/
theorem joint_kernel_factorizes (tag : Fin n) (amplitude : Fin n → Fin r → ℂ)
    (certain : outsideWeight tag amplitude = 0) (i j : Fin n) (a b : Fin r) :
    amplitude i a * star (amplitude j b) =
      stockProjector tag i j * (amplitude tag a * star (amplitude tag b)) := by
  have support := zero_outside_amplitudes tag amplitude certain
  by_cases hi : i = tag
  · subst i
    by_cases hj : j = tag
    · subst j
      simp [stockProjector]
    · simp [stockProjector, hj, support j hj b]
  · simp [stockProjector, hi, support i hi a]

/-- With the selected line normalized, all local stock probabilities,
including incompatible analyzers, are fixed by this projector. -/
theorem local_state_is_stock_projector (tag : Fin n)
    (amplitude : Fin n → Fin r → ℂ)
    (certain : outsideWeight tag amplitude = 0)
    (normalized : ∑ a, amplitude tag a * star (amplitude tag a) = 1) :
    localDensity amplitude = stockProjector tag := by
  funext i j
  unfold localDensity
  calc
    ∑ a, amplitude i a * star (amplitude j a) =
        ∑ a, stockProjector tag i j * (amplitude tag a * star (amplitude tag a)) := by
      apply Finset.sum_congr rfl
      intro a _
      exact joint_kernel_factorizes tag amplitude certain i j a a
    _ = stockProjector tag i j := by
      rw [← Finset.mul_sum, normalized, mul_one]

def applyKernel (kernel : Fin n → Fin s → Fin n → Fin r → ℂ)
    (amplitude : Fin n → Fin r → ℂ) (i : Fin n) (b : Fin s) : ℂ :=
  ∑ j, ∑ a, kernel i b j a * amplitude j a

/-- Checking zero complement weight on every sharp peer column suffices for
arbitrary coherent peers and retained references. The sums are amplitude
sums before any outcome is read, so this is not a sequence of projections. -/
theorem no_leak_for_superpositions (tag : Fin n)
    (kernel : Fin n → Fin s → Fin n → Fin r → ℂ)
    (sharp : ∀ a, outsideWeight tag (fun i b => kernel i b tag a) = 0)
    (amplitude : Fin n → Fin r → ℂ)
    (certain : outsideWeight tag amplitude = 0) :
    outsideWeight tag (applyKernel kernel amplitude) = 0 := by
  have support := zero_outside_amplitudes tag amplitude certain
  have columns := fun a => zero_outside_amplitudes tag (fun i b => kernel i b tag a) (sharp a)
  have zero : ∀ i, i ≠ tag → ∀ b, applyKernel kernel amplitude i b = 0 := by
    intro i hi b
    unfold applyKernel
    apply Finset.sum_eq_zero
    intro j _
    apply Finset.sum_eq_zero
    intro a _
    by_cases hj : j = tag
    · subst j
      rw [columns a i hi b, zero_mul]
    · rw [support j hj a, mul_zero]
  unfold outsideWeight
  apply Finset.sum_eq_zero
  intro i hi
  apply Finset.sum_eq_zero
  intro b _
  rw [zero i (Finset.mem_erase.mp hi).1 b, Complex.normSq_zero]

/-- A complete native service whose sharp columns cannot leave the selected
line preserves the entire local state, without inserting a read or reset. -/
theorem native_service_preserves_local_state (tag : Fin n)
    (kernel : Fin n → Fin s → Fin n → Fin r → ℂ)
    (sharp : ∀ a, outsideWeight tag (fun i b => kernel i b tag a) = 0)
    (amplitude : Fin n → Fin r → ℂ)
    (certain : outsideWeight tag amplitude = 0)
    (normalized : ∑ b, applyKernel kernel amplitude tag b *
      star (applyKernel kernel amplitude tag b) = 1) :
    localDensity (applyKernel kernel amplitude) = stockProjector tag := by
  exact local_state_is_stock_projector tag _
    (no_leak_for_superpositions tag kernel sharp amplitude certain) normalized

/-- Exact certainty at each receipt fixes the complete local state there.
This statement counts comparable receipts and assigns no elapsed time. -/
theorem local_state_at_each_receipt (tag : Fin n)
    (amplitude : Nat → Fin n → Fin r → ℂ) (last : Nat)
    (certain : ∀ k ≤ last, outsideWeight tag (amplitude k) = 0)
    (normalized : ∀ k ≤ last,
      ∑ a, amplitude k tag a * star (amplitude k tag a) = 1) :
    ∀ k ≤ last, localDensity (amplitude k) = stockProjector tag := by
  intro k hk
  exact local_state_is_stock_projector tag (amplitude k) (certain k hk) (normalized k hk)

/-- Starting from one herald, arbitrary coherent native services preserve the
state for every finite prefix. The kernel is applied between endpoints without
any intermediate observation. A common finite reference can include all branch
labels of the chosen finite prefix; normalization is the complete-channel
premise. -/
theorem native_sequence_preserves_local_state (tag : Fin n)
    (amplitude : Nat → Fin n → Fin r → ℂ)
    (kernel : Nat → Fin n → Fin r → Fin n → Fin r → ℂ) (last : Nat)
    (born : outsideWeight tag (amplitude 0) = 0)
    (evolves : ∀ k < last, amplitude (k + 1) = applyKernel (kernel k) (amplitude k))
    (sharp : ∀ k < last, ∀ a,
      outsideWeight tag (fun i b => kernel k i b tag a) = 0)
    (normalized : ∀ k ≤ last,
      ∑ a, amplitude k tag a * star (amplitude k tag a) = 1) :
    ∀ k ≤ last, localDensity (amplitude k) = stockProjector tag := by
  have certainty : ∀ k ≤ last, outsideWeight tag (amplitude k) = 0 := by
    intro k
    induction k with
    | zero => exact fun _ => born
    | succ k ih =>
      intro bounded
      have earlier : k < last := bounded
      rw [evolves k earlier]
      exact no_leak_for_superpositions tag (kernel k) (sharp k earlier)
        (amplitude k) (ih (Nat.le_of_lt earlier))
  exact local_state_at_each_receipt tag amplitude last certainty normalized

#print axioms zero_outside_amplitudes
#print axioms joint_kernel_factorizes
#print axioms local_state_is_stock_projector
#print axioms no_leak_for_superpositions
#print axioms native_service_preserves_local_state
#print axioms local_state_at_each_receipt
#print axioms native_sequence_preserves_local_state

end ReciprocalSeam.RankOnePersistence
