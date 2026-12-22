import Mathlib.Data.Nat.Basic
import Mathlib.Util.AssertNoSorry

/-!
Follow one hand in the actual order of contacts it participates in.
Orient each contact from its current home. A nonzero gain sends the
hand to the other home. A write reads a hand exactly when its final
home changed during the write and its final load is one.

The hypotheses give the arithmetic of repair and the ordering along
the path. They say nothing about phase, entanglement or detector choices.
-/

namespace UnisonKnot.Survival

structure Contact where
  here : ℕ
  there : ℕ
  left : ℕ
  right : ℕ

def Contact.legal (c : Contact) : Prop :=
  c.here ≤ 2 ∧ c.there ≤ 2 ∧ c.here + c.there = c.left + c.right ∧
  c.left ≤ c.right + 1 ∧ c.right ≤ c.left + 1

def Contact.strict (c : Contact) : Prop :=
  (c.here = 0 ∧ c.there = 2) ∨ (c.here = 2 ∧ c.there = 0)

/-- Load at the hand's destination after this appointment. -/
def Contact.load (c : Contact) : ℕ :=
  if c.here = c.left then c.left else c.right

/-- On a move the new home itself changed at this contact. Otherwise
the hand stays and the old flag survives. -/
def Contact.changed (c : Contact) (prior : Bool) : Bool :=
  if c.here = c.left then prior else decide (c.there ≠ c.right)

def ordered : ℕ → List Contact → Prop
  | _, [] => True
  | n, c :: cs => c.legal ∧ c.here = n ∧ ordered c.load cs

def willRead : ℕ → Bool → List Contact → Bool
  | n, changed, [] => changed && decide (n = 1)
  | _, changed, c :: cs => willRead c.load (c.changed changed) cs

theorem single_moves_as_single (c : Contact) (h : c.legal) (a : c.here = 1) :
    c.load = 1 ∧ c.changed true = true := by
  unfold Contact.legal at h
  unfold Contact.load Contact.changed
  split
  · exact ⟨by omega, rfl⟩
  · exact ⟨by omega, decide_eq_true (by omega)⟩

theorem strict_marks_both (c : Contact) (h : c.legal) (s : c.strict) (prior : Bool) :
    c.load = 1 ∧ c.changed prior = true := by
  unfold Contact.legal at h
  unfold Contact.strict at s
  unfold Contact.load Contact.changed
  split
  · omega
  · exact ⟨by omega, decide_eq_true (by omega)⟩

theorem stays_marked (cs : List Contact) (ok : ordered 1 cs) :
    willRead 1 true cs = true := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    obtain ⟨legal, start, tail⟩ := ok
    obtain ⟨load, changed⟩ := single_moves_as_single c legal start
    rw [willRead, load, changed]
    rw [load] at tail
    exact ih tail

/-- Apply once per orientation of a strict contact. Each outgoing hand
is read at the end of this very write, regardless of further moves. -/
theorem strict_read (c : Contact) (cs : List Contact) (prior : Bool)
    (s : c.strict) (ok : ordered c.here (c :: cs)) :
    willRead c.here prior (c :: cs) = true := by
  obtain ⟨legal, _, tail⟩ := ok
  obtain ⟨load, changed⟩ := strict_marks_both c legal s prior
  rw [willRead, load, changed]
  rw [load] at tail
  exact stays_marked cs tail

theorem no_read_before_strict (cs : List Contact) (none : ∀ c ∈ cs, ¬ c.strict)
    (n : ℕ) (prior : Bool) (defect : n = 0 ∨ n = 2) (ok : ordered n cs) :
    willRead n prior cs = false := by
  induction cs generalizing n prior with
  | nil =>
    have h : n ≠ 1 := by omega
    simp [willRead, h]
  | cons c cs ih =>
    obtain ⟨legal, start, tail⟩ := ok
    have no := none c (List.mem_cons_self ..)
    have same : c.load = n := by
      unfold Contact.legal at legal
      unfold Contact.strict at no
      unfold Contact.load
      split <;> omega
    rw [willRead]
    exact ih (fun a h => none a (List.mem_cons_of_mem c h)) c.load (c.changed prior)
      (by rw [same]; exact defect) tail

assert_no_sorry strict_read
assert_no_sorry no_read_before_strict

end UnisonKnot.Survival
