import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
L2-1552002. Home 242 keeps its last outgoing load on write 3 and
the position of 105 on write 4. Compare these two readings with
the signed transfer at 105–107 on write 3. The hypotheses concern
the feeder sums, terminal slots, next ballot and a possible tie.
The closing meter C in the ordering proof belongs to 105–242
(edge 168). The observer's decoder does not read any meter.
-/

namespace Thread.Remote

def mark (load position : ℕ) : Prop := load = 1 ∧ position = 2

noncomputable def priority (lo hi : ℕ) (C : ℝ) : ℝ :=
  let d := (lo : ℝ) - hi
  d * C - |d| / 2

/-- Rank of the second ballot under descending stable sort. The first
partner wins a tie with it and the third loses a tie with it. -/
noncomputable def slot (first target last : ℝ) : ℕ :=
  1 + (if target ≤ first then 1 else 0) + (if last > target then 1 else 0)

/-- In ballot order [243,105,254], only 105 has lower address than 242.
The other two partners end single under the admission test. -/
noncomputable def order242 (t x : ℕ) (A C B : ℝ) : ℕ :=
  slot (priority t 1 A) (priority x t C) (priority t 1 B)

theorem middle (s : ℝ) : slot 0 s 0 = 2 ↔ s = 0 := by
  rcases lt_trichotomy s 0 with h | h | h
  · simp [slot, h.le, h, h.ne]
  · simp [slot, h]
  · simp [slot, not_le.mpr h, not_lt.mpr h.le, h.ne']

/-- When 242 ends single, the other two scores vanish. At a vacant
105 the exceptional score is zero exactly at C = -1/2. -/
theorem appointment (x : ℕ) (A C B : ℝ) (hx : x ≤ 1) :
    order242 1 x A C B = 2 ↔ x = 1 ∨ C = -(1/2) := by
  have eq (m : ℝ) : priority 1 1 m = 0 := by simp [priority]
  unfold order242
  rw [eq, eq, middle]
  rcases (show x = 0 ∨ x = 1 by omega) with rfl | rfl
  · norm_num [priority]
    constructor <;> intro h <;> linarith
  · simp [eq]

/-- a is the incoming load at 105 on the final 105–107 contact,
t is the complementary output retained by 242, and x is the
outgoing load at 105. Thus x = a+1 means signed gain J = +1.
The next appointment matters only on the single branch. -/
theorem read242 (a t x position : ℕ) (A C B : ℝ)
    (feeder : a + t = 1) (hx : x ≤ 1)
    (next : t = 1 → position = order242 t x A C B)
    (strict : t = 1 → x = 0 → C ≠ -(1/2)) :
    mark t position ↔ x = a + 1 := by
  by_cases ht : t = 1
  · have ha : a = 0 := by omega
    rw [mark, next ht, ht, appointment x A C B hx, ha]
    simp only [true_and]
    constructor
    · rintro (h | c)
      · exact h
      · by_contra h
        exact strict ht (by omega) c
    · exact Or.inl
  · unfold mark
    omega

/-- Insert the terminal odd-unit split used in Native.after directly.
A true last winner puts the extra unit at the lower home 105. -/
theorem fromOffers (a b t x position : ℕ) (w : Bool) (A C B : ℝ)
    (first : a + t = 1) (second : b ≤ 1)
    (split : x = (a + b + (if w then 1 else 0)) / 2)
    (next : t = 1 → position = order242 t x A C B)
    (strict : t = 1 → x = 0 → C ≠ -(1/2)) :
    mark t position ↔ a = 0 ∧ b = 1 ∧ w = true := by
  have hx : x ≤ 1 := by split_ifs at split <;> omega
  rw [read242 a t x position A C B first hx next strict]
  cases w <;> simp at split ⊢ <;> omega

/-- If the ballot replaces the observed order, the detector marks
even a 0–0 input with no transfer. The actual order rejects this
example for any nonexceptional meter. -/
theorem forcedBallot (A C B : ℝ) (strict : C ≠ -(1/2)) :
    mark 1 2 ∧ ¬mark 1 (order242 1 0 A C B) := by
  simp [mark, appointment 0 A C B (by decide)]
  simpa using strict

/-- The tie makes the same absent transfer indistinguishable from
a positive one with this instrument. -/
theorem tied (A B : ℝ) :
    mark 1 (order242 1 0 A (-(1/2)) B) ∧ mark 1 (order242 1 1 A (-(1/2)) B) := by
  simp [mark, appointment 0 A _ B (by decide), appointment 1 A _ B (by decide)]

/-- Other occurrences can have either address orientation. In order242
take the feeder endpoint first on the middle edge. Negate its meter
if this reverses address order. The first and last scores are zero
on the single branch, regardless of their orientation. -/
theorem reversed (i j : ℕ) (C : ℝ) :
    priority j i C = priority i j (-C) := by
  unfold priority
  dsimp
  rw [abs_sub_comm]
  ring

/-- The other odd feeder sum is three. A successful mark then reports
release of a unit by the endpoint. The exceptional meter has opposite sign. -/
theorem appointmentDouble (x : ℕ) (A C B : ℝ) (lo : 1 ≤ x) (hi : x ≤ 2) :
    order242 1 x A C B = 2 ↔ x = 1 ∨ C = 1/2 := by
  have eq (m : ℝ) : priority 1 1 m = 0 := by simp [priority]
  unfold order242
  rw [eq, eq, middle]
  rcases (show x = 1 ∨ x = 2 by omega) with rfl | rfl
  · simp [eq]
  · norm_num [priority]
    constructor <;> intro h <;> linarith

theorem readDouble (a t x position : ℕ) (A C B : ℝ)
    (feeder : a + t = 3) (bound : a ≤ 2) (lo : 1 ≤ x) (hi : x ≤ 2)
    (next : t = 1 → position = order242 t x A C B)
    (strict : t = 1 → x = 2 → C ≠ 1/2) :
    mark t position ↔ a = x + 1 := by
  by_cases ht : t = 1
  · have ha : a = 2 := by omega
    rw [mark, next ht, ht, appointmentDouble x A C B lo hi, ha]
    constructor
    · rintro ⟨_, h | c⟩
      · omega
      · by_contra h
        exact strict ht (by omega) c
    · intro h
      exact ⟨rfl, Or.inl (by omega)⟩
  · unfold mark
    omega

assert_no_sorry middle
assert_no_sorry appointment
assert_no_sorry read242
assert_no_sorry fromOffers
assert_no_sorry forcedBallot
assert_no_sorry tied
assert_no_sorry reversed
assert_no_sorry appointmentDouble
assert_no_sorry readDouble

end Thread.Remote
