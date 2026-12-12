import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.TransferClock

/-- The two unwrapped, signed phase readings on a blank contact. -/
theorem gains (q a big small : ℝ)
    (neg : big = -9*q - 3*a) (pos : small = -q + a) :
    q = -(big + 3*small)/12 ∧ a = small - (big + 3*small)/12 := by
  constructor <;> linarith

/-- With arbitrary layout and exit prices, opposite one-sided error bounds
already suffice. Noise on each clock enters with the same coefficient. -/
theorem bound (a b c d layoutI layoutII home away err noise : ℝ)
    (mixed : 1/6 ≤ (d-c) - (b-a) + 4*noise)
    (ia : a - (layoutI + home) ≤ err)
    (ib : (layoutI + away) - b ≤ err)
    (ic : (layoutII + home) - c ≤ err)
    (id : d - (layoutII + away) ≤ err) :
    1/24 ≤ err + noise := by
  linarith

/-- A single anchor's two distances x and y to the opposite probes
obey the triangle inequality. Each blank contact costs one half. -/
theorem anchors (x y : ℝ) (apart : 8 ≤ x + y) :
    37/36 ≤ ((x+y)/2 - 19/18 - 8/9)/2 ∧
    55/54 ≤ ((x+y)/2 - 53/54 - 53/54)/2 := by
  constructor <;> linarith

assert_no_sorry gains
assert_no_sorry bound
assert_no_sorry anchors
end ReciprocalSeam.TransferClock
