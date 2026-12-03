import Mathlib

namespace ReciprocalSeam.Fragmentation

/-- (q) is the sharp charge in thirds. This compares the measured regional
sum through a finite sequence of native operations within the proved domain. -/
def SameResidue (before after : ℤ) : Prop :=
  ∃ k : ℤ, after - before = 3 * k

theorem sameResidue_trans {a b c : ℤ}
    (h : SameResidue a b) (g : SameResidue b c) : SameResidue a c := by
  obtain ⟨j, hj⟩ := h
  obtain ⟨k, hk⟩ := g
  exact ⟨j + k, by omega⟩

theorem throughout_history (q : ℕ → ℤ)
    (step : ∀ i, SameResidue (q i) (q (i+1))) (n : ℕ) :
    SameResidue (q 0) (q n) := by
  induction n with
  | zero => exact ⟨0, by simp⟩
  | succ n ih => exact sameResidue_trans ih (step n)

theorem region_residue {ι : Type*} (region : Finset ι) (a b : ι → ℤ)
    (site : ∀ i ∈ region, SameResidue (a i) (b i)) :
    SameResidue (∑ i ∈ region, a i) (∑ i ∈ region, b i) := by
  classical
  induction region using Finset.induction_on with
  | empty => exact ⟨0, by simp⟩
  | @insert i rest hi ih =>
    obtain ⟨j, hj⟩ := site i (Finset.mem_insert_self _ _)
    obtain ⟨k, hk⟩ := ih fun p hp => site p (Finset.mem_insert_of_mem hp)
    refine ⟨j + k, ?_⟩
    simp only [Finset.sum_insert hi]
    omega

theorem excludes_one_third_excess {reference before after : ℤ}
    (prep : SameResidue reference before) (history : SameResidue before after) :
    after - reference ≠ -1 := by
  obtain ⟨k, hk⟩ := sameResidue_trans prep history
  omega

theorem excludes_half_excess {reference after : ℤ}
    (h : SameResidue reference after) : 2 * (after - reference) ≠ -3 := by
  obtain ⟨k, hk⟩ := h
  omega

/-- The control and the native branch agree on the total, despite
different readable excesses in the three disjoint regions. -/
theorem finite_control :
    ([-3, 0, 0, 0] : List ℤ).sum = ([0, -1, -1, -1] : List ℤ).sum ∧
    ¬ SameResidue 0 (-1) := by
  constructor
  · decide
  · rintro ⟨k, hk⟩
    omega

end ReciprocalSeam.Fragmentation
