import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.Binary

/-- The tail includes all n ≥ 3, finite-phase and read errors. -/
theorem three (d0 d1 d2 a b c tail ε : ℝ)
    (h : 4*b-c-3*a = 4*(d0+d1/2+d2/8)-(d0+d1+d2/2)-3*d0 + tail)
    (e : tail ≤ ε) : 4*b-c-3*a-ε ≤ d1 := by linarith

/-- At half power, probability left after zero and one has weight ≤ 1/8. -/
theorem two (d0 d1 q ε : ℝ)
    (h : q ≤ d0 + d1/2 + (1-d0-d1)/8 + ε) :
    (q-ε-(7*d0+1)/8)*8/3 ≤ d1 := by linarith

/-- At the crossing of the vacuum and two-count weights, each nuisance
has coefficient at most one. -/
theorem one (d1 q t ε tail : ℝ)
    (h : q ≤ t*d1 + tail + ε) (e : tail ≤ 1-d1) :
    q-ε-1 ≤ (t-1)*d1 := by linarith

/-- Invert the passive loss and the maximum feed from other sectors. -/
theorem loss (p d L U : ℝ) (lo : L ≤ d) (hi : d ≤ U)
    (kept : 15/16*p ≤ d) (feed : d ≤ 15/16*(p+(1-p)/8)) :
    (L*16/15-1/8)*8/7 ≤ p ∧ p ≤ U*16/15 := by
  constructor <;> linarith

assert_no_sorry three
assert_no_sorry two
assert_no_sorry one
assert_no_sorry loss
end ReciprocalSeam.OW04.Binary
