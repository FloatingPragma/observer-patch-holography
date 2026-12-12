import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Units are chosen so the colour response is 1 and the parent is −3.
The alphabet contains signed differences on every admitted stock pair. -/
namespace ReciprocalSeam.ShiftCounts

noncomputable def base : Finset ℝ := {0, 1, -1, 3, -3, 4, -4}

theorem base_size : base.card = 7 := by
  norm_num [base, Finset.card_insert_of_notMem]

private theorem member {x : ℝ} (hx : x ∈ base)
    (ha : x - 1 ∈ base) (hb : x + 3 ∈ base) :
    x = 0 ∨ x = 1 ∨ x = -3 := by
  simp [base] at hx
  rcases hx with h|h|h|h|h|h|h <;> subst x <;> norm_num [base] at *

/-- A symmetric menu of size at most eight has no room for a new pair. -/
theorem no_extra {T : Finset ℝ} (incl : base ⊆ T)
    (rev : ∀ x ∈ T, -x ∈ T) (bound : T.card ≤ 8) : T ⊆ base := by
  intro x hx
  by_contra h
  have hn : -x ∉ base := by
    intro neg
    simp [base] at neg
    rcases neg with e|e|e|e|e|e|e <;> apply h <;> simp [base] <;> grind
  have hne : x ≠ -x := by
    intro eq
    apply h
    have zero : x = 0 := by linarith
    simp [zero, base]
  have sub : insert x (insert (-x) base) ⊆ T :=
    Finset.insert_subset hx (Finset.insert_subset (rev x hx) incl)
  have le := (Finset.card_le_card sub).trans bound
  rw [Finset.card_insert_of_notMem (by simp [hne, h]),
      Finset.card_insert_of_notMem hn, base_size] at le
  norm_num at le

/-- No assumptions on the signs, size or distinctness of the two weak responses. -/
theorem whole {u v : ℝ} {T : Finset ℝ} (add : u + v = -3)
    (incl : base ⊆ T) (rev : ∀ x ∈ T, -x ∈ T) (bound : T.card ≤ 8)
    (tests : ∀ x, x = u ∨ x = v → x ∈ T ∧ x - 1 ∈ T ∧ x + 3 ∈ T) :
    (u = 0 ∧ v = -3) ∨ (u = -3 ∧ v = 0) := by
  have sub := no_extra incl rev bound
  have small (x : ℝ) (hx : x = u ∨ x = v) := by
    obtain ⟨a,b,c⟩ := tests x hx
    exact member (sub a) (sub b) (sub c)
  rcases small u (.inl rfl) with hu|hu|hu <;>
    rcases small v (.inr rfl) with hv|hv|hv <;>
      subst u <;> subst v <;> norm_num at *

#print axioms whole
end ReciprocalSeam.ShiftCounts
