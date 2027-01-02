/-!
OW-04 · Local inference from clearance totals.

Fix one worker. No incoming payment occurs during either batch. The worker
can spend any affordable count, even its last unit. A count depends only
on the current hand and stock, with one function across preparations.
Every payment advances the hand. Grants change only stock. A zero count
ends an isolated run, since the input stays unchanged. The laboratory
observes totals at clearance, never the division into visits.

The worker is arbitrary, so different workers can have different functions.
No bound on the number of visits, reserve or first-turn count is assumed.
-/

namespace FreePersistence.Batches

abbrev Hand := Fin 3
abbrev Policy := Hand → Nat → Nat

def turn (h : Hand) (n : Nat) : Hand := ⟨(h.val + n) % 3, by omega⟩

private theorem turn_zero (h : Hand) : turn h 0 = h := by
  apply Fin.ext
  simp [turn]

private theorem turn_add (h : Hand) (a b : Nat) :
    turn (turn h a) b = turn h (a + b) := by
  apply Fin.ext
  simp only [turn]
  omega

/-- A finite clearance from a given hand and stock, indexed by total debits. -/
inductive Clears (s : Policy) : Hand → Nat → Nat → Prop
  | stop {h n} (idle : s h n = 0) : Clears s h n 0
  | pay {h n m} (active : 0 < s h n) (funded : s h n ≤ n)
      (tail : Clears s (turn h (s h n)) (n - s h n) m) :
      Clears s h n (s h n + m)

/-- Two grants from zero with clearance in between. Only the sum is given. -/
def Split (s : Policy) (h : Hand) (a b total : Nat) : Prop :=
  ∃ i j, Clears s h a i ∧ Clears s (turn h i) (a - i + b) j ∧ i + j = total

variable {s : Policy} {h : Hand} {n m l : Nat}

theorem Clears.terminal (run : Clears s h n m) : s (turn h m) (n - m) = 0 := by
  induction run with
  | stop idle => simpa [turn_zero] using idle
  | pay _ _ _ ih => rwa [turn_add, Nat.sub_sub] at ih

theorem Clears.bounds (run : Clears s h n m) :
    s h n ≤ m ∧ m ≤ n ∧ (0 < m → 0 < s h n) := by
  induction run with
  | stop idle => omega
  | pay _ _ _ ih => omega

theorem Clears.unique (first : Clears s h n m) (second : Clears s h n l) : m = l := by
  induction first generalizing l with
  | stop idle => have := second.bounds; omega
  | pay active _ _ ih =>
    cases second with
    | stop idle => omega
    | pay _ _ tail => rw [ih tail]

/-- A bill of three from four leaves one at a quiet hand. -/
theorem quiet_of_four (four : Clears s h 4 3) : s h 1 = 0 := by
  have endHand : turn h 3 = h := by
    apply Fin.ext
    simp only [turn]
    omega
  simpa [endHand] using four.terminal

/-- For a balance-only response, paying twice at two would leave nothing,
so the second two would also pay twice. Activity at two excludes zero. -/
theorem balance_only (f : Nat → Nat)
    (four : Clears (fun _ => f) h 4 3)
    (split : Split (fun _ => f) h 2 2 3) (active : 0 < f 2) :
    f 1 = 0 ∧ f 2 = 1 := by
  refine ⟨quiet_of_four four, ?_⟩
  obtain ⟨i, j, left, right, total⟩ := split
  have first : f 2 ≤ i ∧ i ≤ 2 := ⟨left.bounds.1, left.bounds.2.1⟩
  by_cases all : i = 2
  · subst i
    have second : f 2 ≤ j := right.bounds.1
    omega
  · omega

/-- The first clearance of the split has the same total as a separate
three-grant test. This follows from determinism, without reading the split. -/
theorem after_three (three : Clears s h 3 2) (split : Split s h 3 1 3) :
    s (turn h 2) 1 = 0 ∧ s (turn h 2) 2 = 1 := by
  obtain ⟨i, j, left, right, total⟩ := split
  have eq : i = 2 := left.unique three
  subst i
  have last : Clears s (turn h 2) 2 j := right
  have := last.bounds
  exact ⟨three.terminal, by omega⟩

/-- All three initial hands cover all three hands after two issues.
No activity assumption, single-grant trial or four-grant test is needed. -/
theorem all_hands (three : ∀ h, Clears s h 3 2)
    (split : ∀ h, Split s h 3 1 3) (q : Hand) : s q 1 = 0 ∧ s q 2 = 1 := by
  have back : turn (turn q 1) 2 = q := by
    rw [turn_add]
    apply Fin.ext
    simp only [turn]
    omega
  simpa only [back] using after_three (three (turn q 1)) (split (turn q 1))

/- A counterexample if the first comparison is extended to hand dependence.
   Hand zero spends both units at two. All other choices are unchanged. -/
def rival (h : Hand) (n : Nat) : Nat :=
  if h = 0 ∧ n = 2 then 2 else min 3 (n - 1)

private theorem once (count : s h n = m) (active : 0 < m) (funded : m ≤ n)
    (idle : s (turn h m) (n - m) = 0) : Clears s h n m := by
  subst m
  exact Clears.pay active funded (Clears.stop idle)

theorem rival_bills (q : Hand) :
    Clears rival q 4 3 ∧ Split rival q 2 2 3 ∧ Clears rival q 3 2 ∧
    0 < rival q 2 ∧ rival 0 2 = 2 := by
  have four (r : Hand) : Clears rival r 4 3 :=
    once (by simp [rival]) (by decide) (by decide) (by simp [rival])
  have three (r : Hand) : Clears rival r 3 2 :=
    once (by simp [rival]) (by decide) (by decide) (by simp [rival])
  have two (r : Hand) (hr : r ≠ 0) : Clears rival r 2 1 :=
    once (by simp [rival, hr]) (by decide) (by decide) (by simp [rival])
  refine ⟨four q, ?_, three q, by simp [rival]; split <;> decide, rfl⟩
  by_cases zero : q = 0
  · subst q
    exact ⟨2, 1, once rfl (by decide) (by decide) rfl, two (turn 0 2) (by decide), rfl⟩
  · exact ⟨1, 2, two q zero, three (turn q 1), rfl⟩

/-- Starting at hand one, the third arm leaves hand zero ready. The last
grant makes the rival spend twice, so the total would be four. -/
theorem rival_fails : ¬ Split rival 1 3 1 3 := by
  intro split
  have loss : rival 0 2 = 1 := (after_three (rival_bills 1).2.2.1 split).2
  exact absurd loss (by decide)

end FreePersistence.Batches
