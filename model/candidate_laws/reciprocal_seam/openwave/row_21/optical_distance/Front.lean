import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic

namespace OPH.OpticalDistance

/-- At the kth front the more distant receivers still read zero and the kth
shell reads a strictly positive signal. -/
def Front {V : Type*} (d : V → ℕ) (u : ℕ → V → ℝ) (k : ℕ) : Prop :=
  (∀ v, k < d v → u k v = 0) ∧ (∀ v, k = d v → 0 < u k v)

/-- For a face pulse on a finite closed chart, u k is the face reading at
the (k+1)st sample. Its diagonal recurrence coefficient can have either sign.
The shell conditions below follow from shortest-path distance in the observed
one-step graph and the clock recurrence in the accompanying derivation. -/
theorem front_propagates {V : Type*} [Fintype V]
    (d : V → ℕ) (u : ℕ → V → ℝ) (weight : V → V → ℝ) (diag : V → ℝ)
    (hn : ∀ v w, 0 ≤ weight v w)
    (near : ∀ v w, weight v w ≠ 0 → d v ≤ d w + 1)
    (inner : ∀ v, 0 < d v → ∃ w, d w + 1 = d v ∧ 0 < weight v w)
    (rec : ∀ k v, u (k+2) v = diag v * u (k+1) v - u k v +
                                  ∑ w, weight v w * u (k+1) w)
    (h0 : Front d u 0) (h1 : Front d u 1) : ∀ k, Front d u k := by
  classical
  intro n
  induction n using Nat.twoStepInduction with
  | zero => exact h0
  | one => exact h1
  | more k hk hk1 =>
    constructor
    · intro v h
      rw [rec, hk1.1 v (by omega), hk.1 v (by omega), mul_zero, sub_self, zero_add]
      apply Finset.sum_eq_zero
      intro w _
      by_cases hw : weight v w = 0
      · simp [hw]
      · have hnear := near v w hw
        rw [hk1.1 w (by omega), mul_zero]
    · intro v h
      rw [rec, hk1.1 v (by omega), hk.1 v (by omega), mul_zero, sub_self, zero_add]
      apply Finset.sum_pos'
      · intro w _
        by_cases hw : weight v w = 0
        · simp [hw]
        · have hnear := near v w hw
          by_cases hwk : k+1 = d w
          · exact mul_nonneg (hn v w) (le_of_lt (hk1.2 w hwk))
          · rw [hk1.1 w (by omega), mul_zero]
      · obtain ⟨w, hw, hp⟩ := inner v (by omega)
        exact ⟨w, Finset.mem_univ w, mul_pos hp (hk1.2 w (by omega))⟩

end OPH.OpticalDistance
