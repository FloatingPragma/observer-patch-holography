import Mathlib.Data.Int.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Local bound for the six directions 0,1,4,5,8,9 and their conjugates.
For each assignment on the right, the best left score is the sum
of the absolute values of the six row scores. No joint source is assumed.
-/
namespace UnisonRelay.PortComparison

def s (a : Bool) : ℤ := if a then 1 else -1

def best (t a b c d e f : ℤ) : ℤ :=
  |a + t * (b-c+d-e-f)| +
  |b + t * (a-c+d+e+f)| +
  |c + t * (-a-b+d-e+f)| +
  |d + t * (a+b+c-e+f)| +
  |e + t * (-a+b-c-d+f)| +
  |f + t * (-a+b+c+d+e)|

set_option maxHeartbeats 1500000 in
theorem local_bound : ∀ (port a b c d e f : Bool),
    best (3 * s port) (s a) (s b) (s c) (s d) (s e) (s f) ≤ 36 := by
  decide

theorem one_row (x : Bool) (y : ℤ) : s x * y ≤ |y| := by
  cases x
  · simpa [s] using neg_le_abs y
  · simpa [s] using le_abs_self y

assert_no_sorry one_row
assert_no_sorry local_bound

end UnisonRelay.PortComparison
