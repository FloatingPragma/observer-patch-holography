import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Row02.Trapped

/- On differences from a matched idle history the only denominators in
   (x,y) are powers of three. In ZMod 7, 1/3 is 5. A write of amount j
   at edge a → b changes their charges by j and -j, respectively. -/
abbrev R := ZMod 7

theorem third : (3 : R) * 5 = 1 := by decide

theorem drift (x y : R) : x + 7 * (y - 5*x) * 5 = x := by
  rw [show (7 : R) = 0 by decide]
  ring

theorem edge (a b j : R) :
    (b-a)*j + (a*j + b*(-j)) = 0 := by ring

/-- Each cut may include a batch of writes and a free step. The input
    pairs give the electric and charge-moment differences on each cut. -/
theorem preserved (x m : ℕ → R) (init : x 0 + m 0 = 0)
    (law : ∀ n, x (n+1) - x n + (m (n+1) - m n) = 0) (n : ℕ) :
    x n + m n = 0 := by
  induction n with
  | zero => exact init
  | succ n ih =>
    calc
      _ = (x (n+1) - x n + (m (n+1) - m n)) + (x n + m n) := by ring
      _ = 0 := by rw [law, ih, add_zero]

theorem destination (a b : R) (h : 3*(a-b) = 0) : a = b := by
  revert a b
  decide

def step (x y : ℚ) : ℚ × ℚ := (x+7*(y-x/3)/3, y-x/3)

/-- The transfer adds exactly zero to both endpoint readings for any
    incoming oscillation, including a nonzero common reference. -/
theorem cancellation (x y : ℚ) :
    let first := step (x+27) y
    let second := step (first.1-33) first.2
    let idle := step x y
    (second.1+27, second.2) = step idle.1 idle.2 := by
  dsimp [step]
  apply Prod.ext <;> dsimp <;> ring

assert_no_sorry drift
assert_no_sorry edge
assert_no_sorry preserved
assert_no_sorry destination
assert_no_sorry cancellation

end ReciprocalSeam.Row02.Trapped
