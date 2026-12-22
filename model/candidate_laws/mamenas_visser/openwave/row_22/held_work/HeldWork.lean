import Mathlib.Tactic

namespace OPH.MamenasVisser.HeldWork

open scoped BigOperators

/-- Additive holdings depend only on the separately recovered entry and
exit marginals of each calibrated port. The two joint laws may differ. -/
theorem additive_read {A B : Type} [Fintype A] [Fintype B]
    (p q : A → B → ℝ) (left : A → ℝ) (right : B → ℝ)
    (hL : ∀ a, (∑ b, p a b) = ∑ b, q a b)
    (hR : ∀ b, (∑ a, p a b) = ∑ a, q a b) :
    (∑ a, ∑ b, p a b * (left a + right b)) =
      ∑ a, ∑ b, q a b * (left a + right b) := by
  have expand (r : A → B → ℝ) :
      (∑ a, ∑ b, r a b * (left a + right b)) =
        (∑ a, (∑ b, r a b) * left a) + (∑ b, (∑ a, r a b) * right b) := by
    simp_rw [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul]
    congr 1
    rw [Finset.sum_comm]
    simp_rw [← Finset.sum_mul]
  rw [expand p, expand q]
  simp_rw [hL, hR]

/-- The inferred held energy and the full calibrated material reset agree
when every residual and received rung is included. -/
theorem material_reset (before after residual capture gap : ℝ)
    (recovered : residual + capture = after) :
    (after - before) * gap - (residual + capture - before) * gap = 0 := by
  rw [recovered, sub_self]

/-- A product read can detect a joint covariance even when additive
holding work is zero. This is the binary subarray of the calorimeter. -/
theorem joint_probe (coh cop : Fin 2 → Fin 2 → ℝ)
    (row : ∀ a, coh a 0 + coh a 1 = cop a 0 + cop a 1)
    (col : ∀ b, coh 0 b + coh 1 b = cop 0 b + cop 1 b) :
    coh 0 0 - cop 0 0 = coh 1 1 - cop 1 1 := by
  linarith [row 0, col 1]

/-- Equal local preparation and archive-tape marginals leave an additional
two-source controller contribution as the only connected full-cost term. -/
theorem complete_difference (materialA materialB driveA driveB : ℝ)
    (same : materialA = materialB) :
    (materialA + driveA) - (materialB + driveB) = driveA - driveB := by
  rw [same]
  ring

end OPH.MamenasVisser.HeldWork
