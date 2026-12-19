import Mathlib.Util.AssertNoSorry

/-!
Thread local relay. Index all homes other than M by natural numbers.
Common contacts that avoid M may follow any order with any fixed winners.
The relay itself has at most one intervening contact before B reads it.
A and B must be reached in this order. If B is first, its input is unchanged.
-/

namespace Thread.LocalSignal

abbrev Loads := Nat → Nat

/-- A common contact outside the relay, with left winner encoded as one. -/
structure Move where
  i : Nat
  j : Nat
  different : i ≠ j
  bit : Nat
  valid : bit ≤ 1

def step (p : Move) (x : Loads) (k : Nat) : Nat :=
  let total := x p.i + x p.j
  let left := (total + p.bit) / 2
  if k = p.i then left else if k = p.j then total - left else x k

/-- One less unit somewhere outside M when M wins. -/
def missing (x y : Loads) : Prop :=
  ∃ i, x i = y i + 1 ∧ ∀ j, j ≠ i → x j = y j

theorem stays (p : Move) {x y : Loads} (h : missing x y) :
    missing (step p x) (step p y) := by
  obtain ⟨a, one, rest⟩ := h
  have diff := p.different
  have bit := p.valid
  by_cases hits : a = p.i ∨ a = p.j
  · have pair : x p.i + x p.j = y p.i + y p.j + 1 := by
      rcases hits with hi | hj
      · subst a
        rw [one, rest p.j (Ne.symm diff)]
        omega
      · subst a
        rw [one, rest p.i diff]
        omega
    have left : step p y p.i ≤ step p x p.i ∧
        step p x p.i ≤ step p y p.i + 1 := by
      simp [step]
      omega
    have balance : step p x p.i + step p x p.j =
        step p y p.i + step p y p.j + 1 := by
      simp [step, Ne.symm diff]
      omega
    have outside (k : Nat) (hi : k ≠ p.i) (hj : k ≠ p.j) :
        step p x k = step p y k := by
      have ha : k ≠ a := by omega
      simp [step, hi, hj, rest k ha]
    by_cases changed : step p x p.i = step p y p.i + 1
    · refine ⟨p.i, changed, ?_⟩
      intro k hi
      by_cases hj : k = p.j
      · subst k
        omega
      · exact outside k hi hj
    · refine ⟨p.j, by omega, ?_⟩
      intro k hj
      by_cases hi : k = p.i
      · subst k
        omega
      · exact outside k hi hj
  · have hi : a ≠ p.i := by omega
    have hj : a ≠ p.j := by omega
    refine ⟨a, by simp [step, hi, hj, one], ?_⟩
    intro k hk
    simp [step, rest k hk, rest p.i (Ne.symm hi), rest p.j (Ne.symm hj)]

def run (moves : List Move) (x : Loads) : Loads := moves.foldl (fun y p => step p y) x

theorem path (moves : List Move) {x y : Loads} (h : missing x y) :
    missing (run moves x) (run moves y) := by
  induction moves generalizing x y with
  | nil => exact h
  | cons p tail ih => exact ih (stays p h)

/-- Initial total s at A–M. Save A's new load and follow all appointments
outside M to the next service of M. If the optional contact at M exists,
its fixed winner bit is one when M wins. Any later contacts before B that
avoid M cannot change its input to B. -/
def incoming (s a : Nat) (x : Loads) (moves : List Move)
    (middle : Option (Nat × Nat)) (bit : Nat) : Nat :=
  let atM := (s + bit) / 2
  let other := run moves (fun j => if j = a then s - atM else x j)
  match middle with
  | none => atM
  | some (c,b) => (atM + other c + b) / 2

theorem ordered (s a : Nat) (x : Loads) (moves : List Move)
    (middle : Option (Nat × Nat)) :
    incoming s a x moves middle 0 ≤ incoming s a x moves middle 1 ∧
    incoming s a x moves middle 1 ≤ incoming s a x moves middle 0 + 1 := by
  cases middle with
  | none => simp [incoming]; omega
  | some pair =>
    obtain ⟨c,b⟩ := pair
    simp only [incoming, Nat.add_zero]
    by_cases eq : (s + 1) / 2 = s / 2
    · simp [eq]
    have hit : missing (fun j => if j = a then s - s / 2 else x j)
        (fun j => if j = a then s - (s + 1) / 2 else x j) := by
      refine ⟨a, by simp; omega, ?_⟩
      intro j hj
      simp [hj]
    obtain ⟨i, one, rest⟩ := path moves hit
    by_cases h : c = i
    · subst i
      omega
    · have same := rest c h
      omega

theorem direct (s a : Nat) (x : Loads) (moves : List Move) (odd : s % 2 = 1) :
    incoming s a x moves none 1 = incoming s a x moves none 0 + 1 := by
  simp [incoming]
  omega

assert_no_sorry stays
assert_no_sorry path
assert_no_sorry ordered
assert_no_sorry direct

end Thread.LocalSignal
