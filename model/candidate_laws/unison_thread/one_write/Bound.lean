import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Local transfer logic and the finite inequality on the clock of A.
The correspondence from actual contact slots to local physical events,
support bounds, ruler and lapse hypotheses are separate obligations. -/

namespace Thread.OneWrite

/-- Two loads on an ordered contact. The bit favours the forward home. -/
def repair (a b : Nat) (forward : Bool) : Nat × Nat :=
  let q := (a+b)/2
  if forward then (q,a+b-q) else (a+b-q,q)

/-- The second load is always single before the forward encounter. -/
def relay : Nat → Nat → Nat
  | 0, x => x
  | n+1, x => relay n (repair x 1 true).2

theorem freeRun (n x : Nat) (hx : x = 1 ∨ x = 2) : relay n x = x := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have step : (repair x 1 true).2 = x := by
      rcases hx with h|h <;> subst x <;> decide
    simpa only [relay, step] using ih

/-- Incoming load of the last partner before the final meeting with A.
The actual receiver distinguishes partner 2 from partner 1 even if
neither bit can be recovered from the final sign. -/
def incoming (u v : Nat) (launch pass : Bool) : Nat :=
  let input := relay u (repair 2 1 launch).2
  relay v (repair input 1 pass).2

theorem returns (u v : Nat) (launch pass : Bool) :
    incoming u v launch pass = 2 ↔ launch = true ∧ pass = true := by
  unfold incoming
  have h1 := fun n => freeRun n 1 (Or.inl rfl)
  have h2 := fun n => freeRun n 2 (Or.inr rfl)
  cases launch <;> cases pass <;> simp [repair, h1, h2]

/-- The same signed load can return along a different path after a swap. -/
theorem vacancy : repair 0 1 false = (1,0) ∧ repair 1 0 true = (0,1) := by decide

/-- Bound on a path via a remote patch. The three observations need no
common origin or reading on the far clock. The budget includes every wait. -/
theorem budget {x y z left right W c span N : ℝ}
    (radius : 0 ≤ W) (gap : 0 ≤ c)
    (outbound : c ≤ x - y) (inbound : c ≤ z - y)
    (first : W * (x - y) ≤ left) (last : W * (z - y) ≤ right)
    (causal : left + right ≤ N * span) :
    0 ≤ 2 * W * c ∧ 2 * W * c ≤ N * span := by
  have a := mul_le_mul_of_nonneg_left outbound radius
  have b := mul_le_mul_of_nonneg_left inbound radius
  have h := mul_nonneg radius gap
  constructor <;> linarith

/-- At 216 even rounding down to 6.32 and .225 needs a speed
greater than 1.42 in A clock units if locations and lengths transfer. -/
theorem example216 {W c N : ℝ} (r : 6.32 ≤ W) (h : 0.225 ≤ c)
    (fit : 2 * W * c ≤ N * 2) : 1.42 < N := by
  nlinarith [mul_nonneg (sub_nonneg.mpr r) (sub_nonneg.mpr h)]

/-- At 309 use only the rounded vertex axis under the smaller of
the two follow-up radius bounds. Three available intervals fall short. -/
theorem example309 {W c N : ℝ} (r : 5.78 ≤ W) (h : 0.266 ≤ c)
    (fit : 2 * W * c ≤ N * 3) : 1 < N := by
  nlinarith [mul_nonneg (sub_nonneg.mpr r) (sub_nonneg.mpr h)]

assert_no_sorry freeRun
assert_no_sorry returns
assert_no_sorry vacancy
assert_no_sorry budget
assert_no_sorry example216
assert_no_sorry example309
#print axioms returns
#print axioms budget
#print axioms example216
#print axioms example309

end Thread.OneWrite
