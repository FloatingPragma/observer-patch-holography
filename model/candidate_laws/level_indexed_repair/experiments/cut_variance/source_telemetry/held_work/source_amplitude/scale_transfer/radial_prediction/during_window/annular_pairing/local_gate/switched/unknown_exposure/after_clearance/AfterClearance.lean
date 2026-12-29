import Mathlib.Tactic

namespace OPH.AfterClearance

/-- A common policy can be included in the step by adjoining its observed
    transcript to the state. The relation pairs the histories with matching
    observed transcripts and matching data governing their next transfers. -/
def afterSteps {S : Type*} (step : S → S) : ℕ → S → S
  | 0, s => s
  | n + 1, s => step (afterSteps step n s)

theorem common_readout {S O : Type*} (step : S → S) (read : S → O)
    (related : S → S → Prop)
    (next : ∀ s t, related s t → related (step s) (step t))
    (observable : ∀ s t, related s t → read s = read t)
    (s t : S) (start : related s t) (n : ℕ) :
    read (afterSteps step n s) = read (afterSteps step n t) := by
  apply observable
  induction n with
  | zero => exact start
  | succ n ih => exact next _ _ ih

/-- Any copy into this threshold region preserves the comparison: a sender
    outside its boundary already carries a high mark in the comparison arm.
    New source marks common to the two arms preserve the same implication. -/
theorem protected_copy {H : Type*} (inside highA highB : H → Prop)
    (u v : H) (hv : inside v)
    (protectedRegion : ∀ h, inside h → highA h → highB h)
    (boundary : ¬ inside u → highB u) (fresh : Prop) :
    (highA v ∨ highA u ∨ fresh) → (highB v ∨ highB u ∨ fresh) := by
  rintro (atV | atU | marker)
  · exact Or.inl (protectedRegion v hv atV)
  · by_cases hu : inside u
    · exact Or.inr (Or.inl (protectedRegion u hu atU))
    · exact Or.inr (Or.inl (boundary hu))
  · exact Or.inr (Or.inr marker)

/-- Once an independently matched fresh mark is present, no older
    unequal carried mark below the old ceiling can affect the value. -/
theorem fresh_mark (oldA oldB ceiling fresh : ℕ)
    (a : oldA ≤ ceiling) (b : oldB ≤ ceiling) (h : ceiling < fresh) :
    max fresh oldA = max fresh oldB := by
  rw [max_eq_left (le_trans a h.le), max_eq_left (le_trans b h.le)]

/-- If two proposed physical means differ by delta and the actual
    instrument mean is common, their tolerances must cover delta. -/
theorem mean_gap (a b m err : ℝ) (lo : |a-m| ≤ err) (hi : |b-m| ≤ err) :
    b-a ≤ 2*err := by
  have h1 := (abs_le.mp lo).1
  have h2 := (abs_le.mp hi).2
  linarith

end OPH.AfterClearance
