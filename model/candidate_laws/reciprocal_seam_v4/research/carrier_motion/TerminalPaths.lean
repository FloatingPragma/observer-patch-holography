import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Terminal comparison bounds. The finite transfer and rank certificates are
in terminal_paths.py. -/
namespace ReciprocalSeamV4.TerminalPaths

/-- In one placement, the success probabilities for guessing the distinct
paths have sum at most the available dimension. A price q on one unit of
trace gives the sum of the four largest prior weights when q is the fourth. -/
theorem budget {ι : Type*} (s : Finset ι) (p a : ι → ℝ)
    (q : ℝ) (hq : 0 ≤ q)
    (ok : ∀ i ∈ s, 0 ≤ a i ∧ a i ≤ 1)
    (cap : ∑ i ∈ s, a i ≤ 4) :
    ∑ i ∈ s, p i * a i ≤ 4*q + ∑ i ∈ s, max (p i - q) 0 := by
  calc
    _ ≤ ∑ i ∈ s, (a i * q + max (p i - q) 0) := by
      refine Finset.sum_le_sum ?_
      intro i hi
      obtain ⟨lo, hi'⟩ := ok i hi
      rcases le_total (p i) q with h | h
      · nlinarith [le_max_right (p i - q) 0]
      · nlinarith [le_max_left (p i - q) 0]
    _ ≤ _ := by
      rw [Finset.sum_add_distrib, ← Finset.sum_mul]
      exact add_le_add_left (mul_le_mul_of_nonneg_right cap hq) _

/-- Equal terminal likelihoods allow a single guess per class, regardless of
the later instrument on the released system. -/
theorem sameClass {ι : Type*} (s : Finset ι) (p a : ι → ℝ)
    (m : ℝ) (hm : 0 ≤ m) (bound : ∀ i ∈ s, p i ≤ m)
    (pos : ∀ i ∈ s, 0 ≤ a i)
    (cap : ∑ i ∈ s, a i ≤ 1) :
    ∑ i ∈ s, p i * a i ≤ m := by
  calc
    _ ≤ ∑ i ∈ s, m * a i := Finset.sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_right (bound i hi) (pos i hi)
    _ ≤ _ := by
      rw [← Finset.mul_sum]
      simpa using mul_le_mul_of_nonneg_left cap hm

assert_no_sorry budget
assert_no_sorry sameClass

end ReciprocalSeamV4.TerminalPaths
