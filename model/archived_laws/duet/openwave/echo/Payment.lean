import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

namespace OPH.Duet.Payment

/-- A pentagon reads no change. A payment crosses it with nonzero
signed count. The only local linear amount surviving at nonzero
gain has zero total weight per unit. -/
theorem total_zero (a b net gain : ℝ)
    (observed : gain * ((a + 3*b) * net) = 0)
    (calibrated : gain ≠ 0) (crossing : net ≠ 0) :
    a + 3*b = 0 := by
  exact (mul_eq_zero.mp ((mul_eq_zero.mp observed).resolve_left calibrated)).resolve_right crossing

/-- For any measured scalar projection of the home balances,
a constant rate cannot produce a nonzero change and its negative
in two intervals of strictly positive duration. -/
theorem reversal (rate q t u : ℝ) (ht : 0 < t) (hu : 0 < u)
    (first : t * rate = q) (second : u * rate = -q) :
    q = 0 := by
  have h : (t+u)*rate = 0 := by rw [add_mul, first, second]; ring
  have zero := (mul_eq_zero.mp h).resolve_left (ne_of_gt (add_pos ht hu))
  rw [zero, mul_zero] at first
  exact first.symm

/-- For a face containing the holder, two of the six equiprobable
answers at an approved reserve question change its net count. -/
theorem variance_step (x g : ℝ) :
    ((x+g)^2 + (x-g)^2 + 4*x^2)/6 = x^2 + g^2/3 := by ring

/-- Three faces contain the holder, hence the total squared response
increases by the square of the calibrated gain per such question. -/
theorem growth (m : ℕ → ℝ) (g : ℝ) (start : m 0 = 0)
    (step : ∀ n, m (n+1) = m n + g^2) (n : ℕ) :
    m n = n * g^2 := by
  induction n with
  | zero => simp [start]
  | succ n ih => rw [step, ih, Nat.cast_succ]; ring

assert_no_sorry total_zero
assert_no_sorry reversal
assert_no_sorry variance_step
assert_no_sorry growth

end OPH.Duet.Payment
