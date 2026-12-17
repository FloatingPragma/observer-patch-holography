import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Interval arithmetic and radar identities on the eleven-return reference.
Only the conditional clock argument is formalized. The calibrated transfer,
sign and translation bounds are checked by rail_proper.py. -/

namespace ReciprocalSeamV4.RailProper

/-- The descents on a nonempty route and its reverse partition adjacent
comparisons. A read at the end of each leg costs one full cut. -/
theorem circuit (forward backward edges : ℕ)
    (count : forward + backward + 1 = edges) :
    (forward + 1) + (backward + 1) = edges + 1 := by omega

/-- The two and three return routes leave no alternating time freedom.
The first two routes start together, the third finishes with the long route. -/
theorem increment (a b c d short long : ℝ)
    (ab : c - a = short) (bc : d - b = short) (abc : d - a = long) :
    b - a = long - short ∧ d - c = long - short ∧
    c - b = 2 * short - long := by
  constructor
  · linarith
  constructor <;> linarith

/-- Any gap recovered by subtracting nested flights inherits the sum of
the two tolerances. Both endpoint choices give the same result. -/
theorem allowance (x y a b e f : ℝ) (h : |x - a| ≤ e) (k : |y - b| ≤ f) :
    |(x - y) - (a - b)| ≤ e + f := by
  rw [abs_le] at h k ⊢
  constructor <;> linarith

/-- Every interval in an eleven-date record acquires the calibrated rate.
The last two unit gaps use two and three return loops ending together. -/
theorem rate (t : ℕ → ℝ) (a b : ℝ)
    (short : ∀ i ≤ 8, t (i+2) - t i = a)
    (long : ∀ i ≤ 7, t (i+3) - t i = b)
    (i : ℕ) (hi : i ≤ 9) : t (i+1) - t i = b - a := by
  by_cases h : i ≤ 7
  · have u := short (i+1) (by omega)
    have v := long i h
    rw [show i+1+2 = i+3 by omega] at u
    linarith
  · have u := short (i-2) (by omega)
    have v := long (i-2) (by omega)
    rw [show i-2+2 = i by omega] at u
    rw [show i-2+3 = i+1 by omega] at v
    linarith

/-- A discrepancy on a rectangle cannot be repaired by endpoint delays. -/
theorem rectangle (x y z w a b c d speed : ℝ) (h : speed ≠ 0)
    (eq : (speed*x + a+c) + (speed*y+b+d) =
          (speed*z+a+d) + (speed*w+b+c)) :
    x+y = z+w := by
  apply mul_left_cancel₀ h
  linarith

assert_no_sorry circuit
assert_no_sorry increment
assert_no_sorry allowance
assert_no_sorry rate
assert_no_sorry rectangle

end ReciprocalSeamV4.RailProper
