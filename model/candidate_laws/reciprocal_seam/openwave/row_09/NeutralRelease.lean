import Mathlib

namespace ReciprocalSeam.NeutralRelease

inductive Label where
  | vacancy | red | green | blue | upper | lower | double
  deriving DecidableEq

open Label

/-- Output support of one completed primary comparison on the material labels.
The adjacent replay checks this support and the signed electric terms in the two runtimes. -/
def Primary (a b u v : Label) : Prop :=
  if (a = double ∧ b = vacancy) ∨ (a = vacancy ∧ b = double)
  then (u = upper ∧ v = lower) ∨ (u = lower ∧ v = upper)
  else u = a ∧ v = b

theorem upper_stays_left {b u v : Label} (h : Primary upper b u v) :
    u = upper ∧ v = b := by simpa [Primary] using h

theorem upper_stays_right {a u v : Label} (h : Primary a upper u v) :
    u = a ∧ v = upper := by simpa [Primary] using h

/-- An additive offset in the energy dictionary on this closed neutral/charged channel. -/
def energyOffset (ε : ℚ) : Label → ℚ
  | upper => ε
  | lower => 1 - ε
  | double => 1
  | _ => 0

theorem primary_sum {a b u v : Label} (h : Primary a b u v) (ε : ℚ) :
    energyOffset ε a + energyOffset ε b = energyOffset ε u + energyOffset ε v := by
  unfold Primary at h
  split at h
  · rename_i source
    rcases source with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;>
      rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> simp [energyOffset]
  · obtain ⟨rfl, rfl⟩ := h
    rfl

theorem exchange_sum (a b : Label) (ε : ℚ) :
    energyOffset ε a + energyOffset ε b = energyOffset ε b + energyOffset ε a := add_comm _ _

theorem fixed_parent_distinct_neutral :
    energyOffset (1/1000) double = energyOffset (1/2) double ∧
    energyOffset (1/1000) vacancy = energyOffset (1/2) vacancy ∧
    energyOffset (1/1000) upper ≠ energyOffset (1/2) upper := by norm_num [energyOffset]

end ReciprocalSeam.NeutralRelease
