import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-! A conditional calculation for the direct and exchanged flight histories.
A sharp record that separates the two branches supplies the hypothesis only
when its distinguishable readings are represented by orthogonal record values.
The branch amplitudes may be entangled with the retained configurations. -/

namespace LevelIndexedRepair.RecordPhase

open scoped BigOperators

/-- One reduced density entry after summing over the discarded record. -/
noncomputable def reducedEntry {K R : Type*} [Fintype R]
    (ψ : K → R → ℂ) (i j : K) : ℂ :=
  ∑ r, ψ i r * star (ψ j r)

/-- If every discarded record value is absent in at least one branch, summing
out that record gives identical reduced density entries for both relative signs.
Any branch weights, including a common normalization, can be absorbed into the
two amplitudes. No factorization of either amplitude is required. -/
theorem sign_invisible_of_disjoint_record {K R : Type*} [Fintype R]
    (direct exchanged : K → R → ℂ)
    (separated : ∀ r, (∀ i, direct i r = 0) ∨ (∀ i, exchanged i r = 0))
    (i j : K) :
    reducedEntry (fun k r => direct k r + exchanged k r) i j =
    reducedEntry (fun k r => direct k r - exchanged k r) i j := by
  unfold reducedEntry
  apply Finset.sum_congr rfl
  intro r _
  rcases separated r with h | h <;> simp [h]

end LevelIndexedRepair.RecordPhase
