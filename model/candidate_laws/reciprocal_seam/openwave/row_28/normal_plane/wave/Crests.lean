import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.WaveCrests

/-- Recover the remote private increment y without a publication step. -/
theorem remote {a b c d e x u v y : ℝ}
    (p : 9*(a+c)-12*b = x) (q : 9*(b+d)-12*c = u)
    (r : 9*(c+e)-12*d = v) (s : 9*(x+v)-12*u = y+c) :
    81*(a+e)-216*(b+d)+305*c = y := by
  linear_combination 9*p - 12*q + 9*r + s

/-- Even uncertain event times separate the long and short intervals. -/
theorem ordered {L S m M : ℝ} (long : 6*m ≤ L) (short : S ≤ 5*M)
    (slope : 5*M < 6*m) : S < L := by
  linarith

/-- A single turn cannot contain both an interior strict peak and an
    interior strict trough in any four chronologically ordered readings. -/
theorem reversals {a b c d : ℝ} (p : b < a) (q : b < c) (r : d < c) :
    ¬ ((a ≤ b ∨ c ≤ b) ∨ (c ≤ b ∨ c ≤ d)) := by
  rintro ((h | h) | (h | h)) <;> linarith

assert_no_sorry remote
assert_no_sorry ordered
assert_no_sorry reversals
end ReciprocalSeam.WaveCrests
