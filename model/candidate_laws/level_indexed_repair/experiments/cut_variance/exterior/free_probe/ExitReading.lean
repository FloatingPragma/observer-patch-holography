import Mathlib.Tactic

namespace OPH.FreeProbe

/-- The number of hits a single terminal payment contributes on a particular outlet. -/
def hit {α : Type*} [DecidableEq α] (outlet reading : α) : ℕ :=
  if outlet = reading then 1 else 0

/-- Two legal, complete serial releases in opposite orders have equal total
counts on each absorbing door. If the source alters the probe's terminal
door, both isolated runs must have had the same terminal door, and the last
payments of the two exchanged runs must also agree. -/
theorem exit_swap {α : Type*} [DecidableEq α] (s h hs sh : α)
    (counts : ∀ k, hit k s + hit k hs = hit k h + hit k sh)
    (changes : hs ≠ h) : s = h ∧ hs = sh := by
  have eq₁ : s = h := by
    by_contra ne
    have c := counts h
    simp [hit, Ne.symm ne, Ne.symm changes] at c
    omega
  refine ⟨eq₁, ?_⟩
  rw [eq₁] at counts
  have c := Nat.add_left_cancel (counts hs)
  by_contra ne
  simp [hit, ne] at c

/-- Once a launch shares the same paying sites and sides, the common prior
number of issues at its next payer cancels from the cyclic reading. -/
theorem first_door_agrees (left right visits : ℕ)
    (agrees : left % 3 = right % 3) :
    (left + visits) % 3 = (right + visits) % 3 := by omega

end OPH.FreeProbe
