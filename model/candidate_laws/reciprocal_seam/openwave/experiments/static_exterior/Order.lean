import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

namespace StaticExterior

/-- If each sign pattern of pairwise preferences is measured then no four
    directions in three dimensions can reproduce all those preferences.
    A linear functional is the dot product with a difference of targets.
    The geometric interpretation of the stations is a separate premise. -/
theorem four_receivers (v : Fin 4 → (Fin 3 → ℝ))
    (table : ∀ s : Fin 4 → Prop, ∃ L : (Fin 3 → ℝ) →ₗ[ℝ] ℝ,
      ∀ i, (s i → 0 < L (v i)) ∧ (¬s i → L (v i) < 0)) : False := by
  have h : LinearIndependent ℝ v := by
    refine Fintype.linearIndependent_iff.mpr ?_
    intro g hg i
    obtain ⟨L, hL⟩ := table (fun j => 0 < g j)
    have pos (j : Fin 4) (hj : g j ≠ 0) : 0 < g j * L (v j) := by
      rcases lt_or_gt_of_ne hj with lt | gt
      · exact mul_pos_of_neg_of_neg lt ((hL j).2 (not_lt_of_ge lt.le))
      · exact mul_pos gt ((hL j).1 gt)
    by_contra hn
    have p : 0 < ∑ j, g j * L (v j) := by
      refine Finset.sum_pos' (fun j _ => ?_) ⟨i, Finset.mem_univ _, pos i hn⟩
      by_cases z : g j = 0
      · simp [z]
      · exact (pos j z).le
    have z := congrArg L hg
    simp only [map_sum, map_smul, smul_eq_mul, map_zero] at z
    exact p.ne' z
  have bad := h.fintype_card_le_finrank
  simp at bad

/-- Discrete arrival order is stable for two errors below half of a tick. -/
theorem ordered (a b x y e : ℝ) (gap : a+1 ≤ b) (small : 2*e < 1)
    (early : x ≤ a+e) (late : b-e ≤ y) : x < y := by linarith

#print axioms four_receivers
#print axioms ordered
end StaticExterior
