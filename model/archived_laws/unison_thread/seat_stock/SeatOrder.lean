import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
L2-1552002, active writes 5 and 6. At 294 the ballot order is
[295,213,300]. In the ambiguous branch a double has left 294 for
213, then either stayed at 213 or moved to 221. At the next opening
294, 295 and 300 are singles. Scores use the lower address first.
The hypotheses concern these local loads and the stable sort.
Neither a closing reading nor a remote word enters the decoder.
-/

namespace Thread.SeatOrder

noncomputable def priority (lo hi C : ℝ) := (lo - hi) * C - |lo - hi| / 2

/-- One-based position of the middle ballot under stable descending sort.
An earlier ballot wins equality. A later ballot must strictly improve. -/
noncomputable def slot (first target last : ℝ) : ℕ :=
  1 + (if target ≤ first then 1 else 0) + (if last > target then 1 else 0)

theorem middle (p : ℝ) : slot 0 p 0 = 2 ↔ p = 0 := by
  rcases lt_trichotomy p 0 with h | h | h
  · simp [slot, h.le, h, h.ne]
  · simp [slot, h]
  · simp [slot, not_le.mpr h, not_lt.mpr h.le, h.ne']

/-- The two competing scores vanish regardless of their closing meters.
Here y is the load at 213. With ballot [293,294,292] the same statement
tests the load at 294 from 295, when its other neighbours are singles. -/
noncomputable def observed (y A C B : ℝ) : ℕ :=
  slot (priority 1 1 A) (priority y 1 C) (priority 1 1 B)

theorem order294 (y A C B : ℝ) (hy : y = 1 ∨ y = 2)
    (strict : y = 2 → C ≠ 1/2) :
    observed y A C B = 2 ↔ y = 1 := by
  have quiet (x : ℝ) : priority 1 1 x = 0 := by simp [priority]
  unfold observed
  rw [quiet, quiet, middle]
  rcases hy with rfl | rfl
  · simp [quiet]
  · have hn : C - 1/2 ≠ 0 := sub_ne_zero.mpr (strict rfl)
    norm_num [priority, hn]

/-- If the nontrivial score ties, this observation loses the distinction. -/
theorem tie (A B : ℝ) : observed 2 A (1/2) B = observed 1 A (1/2) B := by
  norm_num [observed, priority]

/-- In plan order, true gives the surplus to the lower address.
Every new participant enters single. All final comparisons are terminal. -/
def seat (a b c d e f g : Bool) : ℕ :=
  if a then
    if c then (if g then 213 else 221) else (if e then 294 else 300)
  else
    if b then (if f then 212 else 292) else (if d then 293 else 295)

/-- Local split and base-three code. A true flag awards any odd unit here. -/
def split (x y : ℕ) (here : Bool) : ℕ × ℕ :=
  let z := (x + y + (if here then 1 else 0)) / 2
  (z, 27*x + 9*y + 3*z + (x + y - z))

/-- At 294 the partners are 295, 213, 300. Only 213 is lower. -/
def words (a c e : Bool) : ℕ × ℕ × ℕ :=
  let first := split 1 2 a
  let second := split first.1 1 (!c)
  let last := split second.1 1 e
  (first.2, second.2, last.2)

/-- Zero reports the inside group. Only the ambiguous branch reads
the position of 213 on active write 6. -/
def decode (w : ℕ × ℕ × ℕ) (position : ℕ) : ℕ :=
  if w.1 = 50 then 0
  else if w.2.1 = 68 then (if position = 2 then 221 else 213)
  else if w.2.2 = 70 then 294 else 300

theorem read294 (a b c d e f g : Bool) (A C B : ℝ) (position : ℕ)
    (order : a = true → c = true →
      position = observed (if g then 2 else 1) A C B)
    (strict : a = true → c = true → g = true → C ≠ 1/2) :
    decode (words a c e) position = if a then seat a b c d e f g else 0 := by
  cases a
  · rfl
  cases c
  · cases e <;> rfl
  rw [order rfl rfl]
  cases g
  · cases e <;> norm_num [decode, words, split, seat,
      (order294 1 A C B (.inl rfl) (by norm_num)).mpr rfl]
  · have h : observed 2 A C B ≠ 2 := by
      rw [Ne, order294 2 A C B (.inr rfl) (fun _ => strict rfl rfl rfl)]
      norm_num
    cases e <;> norm_num [decode, words, split, seat, h]

def draws := [false, true]

def outcomes : List ℕ :=
  draws.flatMap fun a => draws.flatMap fun b => draws.flatMap fun c =>
  draws.flatMap fun d => draws.flatMap fun e => draws.flatMap fun f =>
  draws.map fun g => seat a b c d e f g

set_option maxRecDepth 4096 in
/-- Equal weights on these settings give each seat probability 1/8.
This is a finite count, with no sampling or independence claim. -/
theorem eight : outcomes.length = 128 ∧
    [295, 294, 292, 213, 293, 300, 212, 221].map (fun i => outcomes.count i) =
      [16, 16, 16, 16, 16, 16, 16, 16] := by decide +kernel

assert_no_sorry middle
assert_no_sorry order294
assert_no_sorry tie
assert_no_sorry read294
assert_no_sorry eight

end Thread.SeatOrder
