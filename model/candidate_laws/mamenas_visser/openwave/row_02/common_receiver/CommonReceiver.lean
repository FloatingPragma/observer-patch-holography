import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

open scoped BigOperators

namespace OPH.MamenasVisser.CommonReceiver

noncomputable def receive (initial donor : ℝ) : ℝ := (initial + donor) / 2

theorem two_contacts (z a b : ℝ) :
    receive (receive z a) b = z / 4 + a / 4 + b / 2 := by
  unfold receive
  ring

theorem connected (z a b : ℝ) :
    receive (receive z a) b - receive (receive z a) z -
      receive (receive z z) b + receive (receive z z) z = 0 := by
  unfold receive
  ring


/-- If every actual energy term depends on at most one of two disjoint deposits,
its connected contribution vanishes. The physical identification is a separate premise. -/
theorem local_work_mixed_difference {ι : Type*} (s : Finset ι)
    (w00 w10 w01 w11 : ι → ℝ)
    (h : ∀ i ∈ s, (w11 i = w10 i ∧ w01 i = w00 i) ∨
                  (w11 i = w01 i ∧ w10 i = w00 i)) :
    ∑ i ∈ s, (w11 i - w10 i - w01 i + w00 i) = 0 := by
  apply Finset.sum_eq_zero
  intro i hi
  rcases h i hi with ⟨h₁, h₂⟩ | ⟨h₁, h₂⟩ <;> rw [h₁, h₂] <;> ring

end OPH.MamenasVisser.CommonReceiver

