import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A test on the number readings of a prepared beam.
The hypotheses about the physical area comparison stay separate. -/
namespace ReciprocalSeam.AreaCounts

open Finset

/-- The last count includes overflow. The input w k is the derivative
of the probability of a count strictly larger than k. -/
theorem steps (A w : ℕ → ℝ) (L : ℕ) :
    (∑ k ∈ range L, w k * (A (k+1) - A k)) =
      (∑ k ∈ range L, ((if k = 0 then 0 else w (k-1)) - w k) * A k) +
        (if L = 0 then 0 else w (L-1)) * A L := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, sum_range_succ, ih]
    simp only [Nat.succ_ne_zero, if_false, Nat.succ_sub_one]
    ring

/-- Two equal thermal bins. The last term detects a surface comparison
that distinguishes the scalar and the longitudinal gradient. -/
theorem split (s g a b : ℝ) :
    s*a + g*b = (s+g)*((a+b)/2) + (s-g)*((a-b)/2) := by ring

/-- Nonnegative frequencies. RMS and mean here refer to the same bin,
and h is the mean of sqrt(1+x^2). -/
theorem positive (b u v h : ℝ) (hb : 0 < b) (hv : 0 < v) (hh : 1 ≤ h) :
    0 < b*(u^2+(2*v-1)/3) + b*h^2/3 := by
  have he : 0 < u^2+(2*v-1)/3+h^2/3 := by nlinarith [sq_nonneg u]
  convert mul_pos hb he using 1
  ring

/-- Once the survey has separately determined its mean loss per extra
count, this is the exact stationarity test for any nonzero beam scale. -/
theorem target (h c r loss : ℝ) (hc : c ≠ 0) (hr : r ≠ 0) :
    r*h - r*c*loss = 0 ↔ loss = h/c := by
  rw [eq_div_iff hc, sub_eq_zero, mul_assoc, mul_right_inj' hr, mul_comm c, eq_comm]

assert_no_sorry steps
assert_no_sorry split
assert_no_sorry positive
assert_no_sorry target

end ReciprocalSeam.AreaCounts
