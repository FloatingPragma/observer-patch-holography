import Mathlib

namespace ReciprocalSeam.PrimaryChargeTransport

/-- Observer reports are expressed in thirds of the calibrated charge.
An integral change is a change by a whole unit in the reference. -/
def IntegralChange (before after : ℤ) : Prop := ∃ k : ℤ, after - before = 3 * k

theorem both_name_same_transfer {l r l' r' : ℤ}
    (total : l' + r' = l + r) (left : IntegralChange l l') :
    ∃ k : ℤ, l' - l = 3 * k ∧ r' - r = -(3 * k) := by
  obtain ⟨k, hk⟩ := left
  exact ⟨k, hk, by omega⟩

theorem total_change {ι : Type*} (region : Finset ι) (before after : ι → ℤ)
    (per_site : ∀ x ∈ region, IntegralChange (before x) (after x)) :
    IntegralChange (∑ x ∈ region, before x) (∑ x ∈ region, after x) := by
  classical
  induction region using Finset.induction_on with
  | empty =>
      exact ⟨0, by simp⟩
  | @insert a s ha ih =>
      obtain ⟨k, hk⟩ := per_site a (Finset.mem_insert_self _ _)
      obtain ⟨m, hm⟩ := ih (fun x hx => per_site x (Finset.mem_insert_of_mem hx))
      refine ⟨k + m, ?_⟩
      simp only [Finset.sum_insert ha]
      omega

theorem history_change (report : ℕ → ℤ)
    (step : ∀ i, IntegralChange (report i) (report (i+1))) (n : ℕ) :
    IntegralChange (report 0) (report n) := by
  induction n with
  | zero => exact ⟨0, by omega⟩
  | succ n ih =>
      obtain ⟨k, hk⟩ := ih
      obtain ⟨m, hm⟩ := step n
      exact ⟨k + m, by omega⟩

theorem no_half_transfer {before after : ℤ}
    (h : IntegralChange before after) : 2 * (after - before) ≠ -3 := by
  obtain ⟨k, hk⟩ := h
  omega

/-- The quiet-swap control exchanges a colour single and an upper weak
single. The two sharp loads agree and the total charge is preserved. -/
theorem control_transfers_one_third : ¬ IntegralChange 1 0 := by
  rintro ⟨k, hk⟩
  omega

end ReciprocalSeam.PrimaryChargeTransport
