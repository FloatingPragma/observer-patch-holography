import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Util.AssertNoSorry

/-! Strict range preferences by five callers. A trial is one ordered
pair of reply stations. Each trial has its own linear functional on
the four homogeneous coordinates of the same five locations. -/
namespace ReciprocalSeam.RangeOrder

theorem missing_split (v : Fin 5 → (Fin 4 → ℝ))
    (read : ∀ s : Fin 5 → Prop, ∃ f : (Fin 4 → ℝ) →ₗ[ℝ] ℝ,
      ∀ i, (s i → 0 < f (v i)) ∧ (¬s i → f (v i) < 0)) : False := by
  have lin : LinearIndependent ℝ v := by
    refine Fintype.linearIndependent_iff.mpr fun g hg i ↦ ?_
    by_contra hi
    obtain ⟨f, hf⟩ := read (fun j ↦ 0 < g j)
    have pos (j : Fin 5) (h : g j ≠ 0) : 0 < g j * f (v j) := by
      rcases lt_or_gt_of_ne h with h'|h'
      · exact mul_pos_of_neg_of_neg h' ((hf j).2 (not_lt_of_ge h'.le))
      · exact mul_pos h' ((hf j).1 h')
    have he : ∑ j, g j * f (v j) = 0 := by
      simpa only [map_sum, map_smul, smul_eq_mul, map_zero] using congrArg f hg
    have hp : 0 < ∑ j, g j * f (v j) := by
      refine Finset.sum_pos' (fun j _ ↦ ?_) ⟨i, Finset.mem_univ i, pos i hi⟩
      by_cases hz : g j = 0
      · simp [hz]
      · exact (pos j hz).le
    exact hp.ne' he
  have bound := lin.fintype_card_le_finrank
  rw [Module.finrank_pi, Fintype.card_fin, Fintype.card_fin] at bound
  exact (by decide : ¬ (5 ≤ 4)) bound

assert_no_sorry missing_split
end ReciprocalSeam.RangeOrder
