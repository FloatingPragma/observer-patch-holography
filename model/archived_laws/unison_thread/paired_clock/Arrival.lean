import Mathlib.Util.AssertNoSorry

/-! Local counts on the measured contact past. Inputs are single except
for 164. Each bit says that the larger numbered endpoint wins the odd unit.
Facts about the input loads, rankings, tree of contacts, the absence of
other arrivals and the timing of 244's last slot are measured separately. -/

namespace Thread.Arrival

def split (lo hi : Nat) (b : Bool) : Nat × Nat :=
  let n := lo + hi
  let share := n / 2
  if b then (share, n - share) else (n - share, share)

def active (u v w : Nat) : Bool := (u != 1 || v != 1) && w == 1

/-- 164–232, 164–244, 244–247, 88–244. If 164 gave up
the double at 232 it may get to 88 first, so leave that input open. -/
def direct (a b c d : Bool) (at88 : Nat) : Bool × Bool :=
  let u := (split 2 1 a).1
  let v := (split u 1 b).2
  let z := split v 1 c
  (z.2 == 2, active v z.1 (split at88 z.1 d).2)

theorem through (a b c d : Bool) :
    let r := direct a b c d 1
    (r.1 ↔ a = false ∧ b = true ∧ c = true) ∧
    (r.2 ↔ a = false ∧ b = true ∧ (c = true ∨ d = false)) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem upstream (b c d : Bool) :
    let r := direct true b c d 2
    ¬r.1 ∧ ¬r.2 := by
  cases b <;> cases c <;> cases d <;> decide

/-- In the other order the first 244–247 encounter has singles at both
ends. 164 may give its double to 167 when it has retained it at 232.
That extra coin cannot restore an earlier arrival or a report at 244. -/
def around (a b c d e f other : Bool) : Bool × Bool :=
  let first := split 2 1 a
  let at164 := (split first.1 1 other).1
  let at304 := (split first.2 1 b).2
  let keep := (split at304 1 c).1
  let at88 := (split 1 keep d).1
  let quiet := split 1 1 false
  let at244 := (split at88 quiet.1 e).2
  (quiet.2 == 2, active quiet.1 at244 (split at164 at244 f).2)

theorem around_corner (a b c d e f other : Bool) :
    let r := around a b c d e f other
    ¬r.1 ∧ (r.2 ↔ a = true ∧ b = true ∧ c = false ∧
      d = false ∧ e = true ∧ f = false) := by
  cases a <;> cases b <;> cases c <;> cases d <;> cases e <;>
    cases f <;> cases other <;> decide

assert_no_sorry through
assert_no_sorry upstream
assert_no_sorry around_corner
#print axioms through
#print axioms upstream
#print axioms around_corner

end Thread.Arrival
