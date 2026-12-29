import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith

namespace OPH.CaptureWork

/-- Units payable by the held receiver after a pump and a probe, less the
two separate yields. The conditional probe yield is read at the next cut. -/
theorem mixed_eq_difference (both pump probe nextProbe : ℤ)
    (sequential : both = pump + nextProbe) :
    both - pump - probe = nextProbe - probe := by omega

/-- On an uninterrupted sequence of pump cuts all intervening probe yields
cancel. No phase distribution is assumed. -/
theorem block (work probe : ℕ → ℤ) (law : ∀ i, work i = probe (i+1) - probe i)
    (n : ℕ) : ∑ i ∈ Finset.range n, work i = probe n - probe 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih, law]
    omega

theorem one_job_bound (work probe : ℕ → ℤ) (law : ∀ i, work i = probe (i+1) - probe i)
    (binary : ∀ i, 0 ≤ probe i ∧ probe i ≤ 1) (n : ℕ) :
    -1 ≤ ∑ i ∈ Finset.range n, work i ∧ ∑ i ∈ Finset.range n, work i ≤ 1 := by
  rw [block work probe law n]
  have h0 := binary 0
  have hn := binary n
  omega

theorem cycle (work probe : ℕ → ℤ) (law : ∀ i, work i = probe (i+1) - probe i)
    (n : ℕ) (returning : probe n = probe 0) :
    ∑ i ∈ Finset.range n, work i = 0 := by
  rw [block work probe law n, returning, sub_self]

end OPH.CaptureWork
