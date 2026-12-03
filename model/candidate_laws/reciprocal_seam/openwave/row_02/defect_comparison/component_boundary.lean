import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.Group.Int.Defs

/-! Each seam contributes its recorded signed increment to its left face and
the opposite increment to its right face. A quiet seam has increment zero.
The measured outer sum is taken over the full oriented boundary of the region. -/

namespace ReciprocalSeam.ComponentBoundary

variable {Face Edge : Type*} [DecidableEq Face]

def faceCurl (edges : Finset Edge) (left right : Edge → Face) (mark : Edge → ℤ)
    (v : Face) : ℤ :=
  ∑ e ∈ edges, ((if v = left e then mark e else 0) - (if v = right e then mark e else 0))

def boundary (edges : Finset Edge) (left right : Edge → Face) (mark : Edge → ℤ)
    (region : Finset Face) : ℤ :=
  ∑ e ∈ edges, ((if left e ∈ region then mark e else 0) - (if right e ∈ region then mark e else 0))

/-- Summing the curls of all enclosed faces counts only the signed crossings. -/
theorem sum_faceCurl_eq_boundary (edges : Finset Edge) (left right : Edge → Face)
    (mark : Edge → ℤ) (region : Finset Face) :
    ∑ v ∈ region, faceCurl edges left right mark v = boundary edges left right mark region := by
  unfold faceCurl boundary
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro e he
  rw [Finset.sum_sub_distrib]
  simp

/-- Each nonzero mark has either both faces inside or both outside a complete
marked component. Quiet boundary edges contribute zero even when they cross. -/
theorem boundary_eq_zero_of_no_crossing_marks (edges : Finset Edge) (left right : Edge → Face)
    (mark : Edge → ℤ) (region : Finset Face)
    (complete : ∀ e ∈ edges, mark e ≠ 0 → (left e ∈ region ↔ right e ∈ region)) :
    boundary edges left right mark region = 0 := by
  unfold boundary
  apply Finset.sum_eq_zero
  intro e he
  by_cases zero : mark e = 0
  · simp [zero]
  · simp [complete e he zero]

/-- An adjoining set of faces with zero *total* curl leaves the outer sum
unchanged. This allows cancellation within the added belt of faces. -/
theorem boundary_union_of_zero_curl (edges : Finset Edge) (left right : Edge → Face)
    (mark : Edge → ℤ) (region belt : Finset Face) (separate : Disjoint region belt)
    (quiet : ∑ v ∈ belt, faceCurl edges left right mark v = 0) :
    boundary edges left right mark (region ∪ belt) = boundary edges left right mark region := by
  rw [← sum_faceCurl_eq_boundary, Finset.sum_union separate, quiet, add_zero, sum_faceCurl_eq_boundary]

end ReciprocalSeam.ComponentBoundary
