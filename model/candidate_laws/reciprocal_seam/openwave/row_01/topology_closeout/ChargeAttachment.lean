import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# What the Reciprocal Seam charge records can identify

An observer compares a transfer at fixed load or across different loads.
A load-proportional offset cancels in the first comparison, but the second
can distinguish it if independently calibrated. A second counterexample
separates invariance of the topology of contours from quantization of their
charge readings: the same source and cut geometry admits a half split while
preserving reciprocity, charge conservation, and every closed cut under any
face circulation. The pinned law is not this alternative.
-/

namespace ReciprocalSeam.ChargeAttachment

open scoped BigOperators

def transfer (before after : ℚ) : ℚ := after - before

theorem transfer_offset (q₀ q₁ n₀ n₁ t : ℚ) :
    transfer (q₀ + t * n₀) (q₁ + t * n₁) = transfer q₀ q₁ + t * (n₁ - n₀) := by
  unfold transfer
  ring

theorem equal_load_transfer_blind (q₀ q₁ n t : ℚ) :
    transfer (q₀ + t * n) (q₁ + t * n) = transfer q₀ q₁ := by
  simp [transfer_offset]

/-- Relative flux-translation interferometry on the two strictly released branches also
cancels their common offset. No statement about the physical phase reader is assumed. -/
theorem strict_branch_spacing_blind (q₀ q₁ q₂ t : ℚ) :
    transfer (q₀ + 2 * t) (q₂ + t) - transfer (q₀ + 2 * t) (q₁ + t) =
      transfer q₀ q₂ - transfer q₀ q₁ := by
  unfold transfer
  ring

/-- One independently read absolute current between unequal loads would distinguish the offset. -/
theorem cross_load_agreement_forces_zero (q₀ q₁ n₀ n₁ t : ℚ)
    (loadChange : n₀ ≠ n₁)
    (agrees : transfer (q₀ + t * n₀) (q₁ + t * n₁) = transfer q₀ q₁) : t = 0 := by
  rw [transfer_offset] at agrees
  have hz : t * (n₁ - n₀) = 0 := by linarith
  exact (mul_eq_zero.mp hz).resolve_right (sub_ne_zero.mpr (Ne.symm loadChange))

/-- The three outward sums of a single oriented triangle. Every other cut sum
of this triangle is a sum of these three owner records. -/
def triangleCuts (f₀₁ f₁₂ f₂₀ : ℚ) : ℚ × ℚ × ℚ :=
  (f₀₁ - f₂₀, f₁₂ - f₀₁, f₂₀ - f₁₂)

theorem triangle_face_preserves_cuts (f₀₁ f₁₂ f₂₀ cycle : ℚ) :
    triangleCuts (f₀₁ + cycle) (f₁₂ + cycle) (f₂₀ + cycle) = triangleCuts f₀₁ f₁₂ f₂₀ := by
  simp [triangleCuts]

/-- Same calibrated initial source, relative to the same exterior reference.
With an alternative half-unit transfer both disjoint endpoints read a half.
The resident cut totals and topology are unchanged by arbitrary face circulation. -/
theorem topology_and_gauss_allow_half_split (cycle : ℚ) :
    triangleCuts 0 0 3 = (-3, 0, 3) ∧
      triangleCuts (3/2 + cycle) cycle (3 + cycle) = (-3/2, -3/2, 3) := by
  refine ⟨by norm_num [triangleCuts], ?_⟩
  have h := triangle_face_preserves_cuts (3/2) 0 3 cycle
  rw [zero_add] at h
  rw [h]
  norm_num [triangleCuts]

/-- A nonempty, independently calibrated neutral closed preparation could
fix the load offset. It is not a consequence of having a closed chart. -/
theorem neutral_preparation_fixes_offset {V : Type*} (owners : Finset V)
    (q n : V → ℚ) (t : ℚ) (hload : ∑ v ∈ owners, n v ≠ 0)
    (neutral : ∑ v ∈ owners, q v = 0)
    (sameReferenceNeutral : ∑ v ∈ owners, (q v + t * n v) = 0) : t = 0 := by
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, neutral, zero_add] at sameReferenceNeutral
  exact (mul_eq_zero.mp sameReferenceNeutral).resolve_right hload

#print axioms transfer_offset
#print axioms equal_load_transfer_blind
#print axioms strict_branch_spacing_blind
#print axioms cross_load_agreement_forces_zero
#print axioms topology_and_gauss_allow_half_split
#print axioms neutral_preparation_fixes_offset

end ReciprocalSeam.ChargeAttachment
