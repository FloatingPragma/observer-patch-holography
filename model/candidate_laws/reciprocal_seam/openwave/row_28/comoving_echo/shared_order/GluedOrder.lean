import Mathlib.Logic.Relation

/-! Glue strict orders on identified events when every history containing a
later event includes all its recorded predecessors with the same order. -/
namespace OPH.Consensus.CausalHistories

variable {Observer Event : Type*}

structure Histories (Observer Event : Type*) where
  sees : Observer → Event → Prop
  before : Observer → Event → Event → Prop
  covers : ∀ y, ∃ i, sees i y
  endpoints : ∀ {i x y}, before i x y → sees i x ∧ sees i y
  agreesOnPast : ∀ {i j x y}, before i x y → sees j y → before j x y
  transitive : ∀ {i x y z}, before i x y → before i y z → before i x z
  irreflexive : ∀ i x, ¬ before i x x

namespace Histories

variable (h : Histories Observer Event)

def precedes (x y : Event) : Prop := ∃ i, h.before i x y

theorem restriction {i x y} (hy : h.sees i y) :
    h.precedes x y ↔ h.before i x y := by
  constructor
  · rintro ⟨j, hj⟩
    exact h.agreesOnPast hj hy
  · exact fun hb => ⟨i, hb⟩

theorem past_closed {i x y} (hy : h.sees i y) (hr : h.precedes x y) :
    h.sees i x := (h.endpoints ((h.restriction hy).mp hr)).1

theorem trans {x y z} (hxy : h.precedes x y) (hyz : h.precedes y z) :
    h.precedes x z := by
  obtain ⟨i, hi⟩ := hyz
  exact ⟨i, h.transitive ((h.restriction (h.endpoints hi).1).mp hxy) hi⟩

theorem irrefl (x : Event) : ¬ h.precedes x x := by
  rintro ⟨i, hi⟩
  exact h.irreflexive i x hi

/-- A chain of positive length in the union can never return to its sender. -/
theorem no_loop (x : Event) : ¬ Relation.TransGen h.precedes x x := by
  intro path
  apply h.irrefl x
  exact path.trans_induction_on (motive := fun {a b} _ => h.precedes a b)
    (fun edge => edge) (fun _ _ left right => h.trans left right)

/-- Uniqueness on the covered events among accounts in which each local
history is past-complete and its internal comparisons are faithfully reproduced. -/
theorem unique (r : Event → Event → Prop)
    (closed : ∀ {i x y}, h.sees i y → r x y → h.sees i x)
    (agrees : ∀ {i x y}, h.sees i x → h.sees i y → (r x y ↔ h.before i x y)) :
    r = h.precedes := by
  funext x y
  apply propext
  obtain ⟨i, hi⟩ := h.covers y
  constructor
  · intro hr
    exact ⟨i, (agrees (closed hi hr) hi).mp hr⟩
  · intro hp
    exact (agrees (h.past_closed hi hp) hi).mpr ((h.restriction hi).mp hp)

end Histories
end OPH.Consensus.CausalHistories
