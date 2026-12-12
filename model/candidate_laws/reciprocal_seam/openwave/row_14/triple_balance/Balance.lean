import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signs and energy on the alternating three-region comparison.
The electric calibration and the reduced matrices are separate receipts. -/
namespace ReciprocalSeam.TripleBalance

/-- Both exterior hand settings may vary independently in [0,1]. -/
theorem ratios {d e u v : ℝ} (hd : 1/2 ≤ d) (he : e ≤ d+3)
    (hu : 0 < u) (hv : 0 < v)
    (left : u*(d+u+v) = 1) (right : v*(e+u+v) = 1) : u^2 < 1/2 := by
  have h : u ≤ v + 3*u*v := by
    nlinarith only [congrArg (fun x : ℝ => u*x) right,
      congrArg (fun x : ℝ => v*x) left, mul_le_mul_of_nonneg_left he (mul_pos hu hv).le]
  have ub : u < 0.705 := by
    by_contra! high
    have vb : 0.22 < v := by
      by_contra! small
      nlinarith only [small, high, h, mul_le_mul_of_nonneg_left small hu.le]
    have low : 1.425 ≤ d+u+v := by linarith
    nlinarith only [high, left, mul_le_mul_of_nonneg_left low hu.le]
  nlinarith only [ub, hu, mul_lt_mul_of_pos_left ub hu]

/-- The middle group has positive charge and each end has negative charge
in units of e. f is a probability normalization, not an electric offset. -/
theorem signs {u v f : ℝ} (hf : 0 < f) (norm : f*(1+u^2+v^2) = 1)
    (x : u^2 < 1/2) (y : v^2 < 1/2) :
    1/6 < f-1/3 ∧ f*u^2-1/3 < 0 ∧ f*v^2-1/3 < 0 := by
  have a := mul_lt_mul_of_pos_left x hf
  have b := mul_lt_mul_of_pos_left y hf
  have c := mul_nonneg hf.le (sq_nonneg u)
  have d := mul_nonneg hf.le (sq_nonneg v)
  constructor
  · nlinarith
  constructor <;> nlinarith

/-- Symmetric contacts need no lower bound on the electric rate for
the open station. y is the positive middle to outer amplitude ratio. -/
theorem symmetric {a t y : ℝ} (hy : 0 < y)
    (line : y^2 = (9*a-1-3*t)*y+2) :
    2 < 2*y^2 ↔ t < 3*a := by
  constructor
  · intro h
    by_contra! bad
    have lo : 1 < y := by
      by_contra! b
      nlinarith only [b, h, mul_le_mul_of_nonneg_left b hy.le]
    nlinarith only [line, lo, h, mul_le_mul_of_nonneg_right bad hy.le]
  · intro h
    by_contra! bad
    have hi : y ≤ 1 := by nlinarith [sq_nonneg (y-1)]
    nlinarith only [line, hi, bad, mul_lt_mul_of_pos_right h hy]

/-- The charged sector may use the cheaper side. Compare the neutral
line r with a charged two-coordinate trial s on that side. -/
theorem transfer {r s d a : ℝ} (hr : 0 ≤ r) (hs : 0 ≤ s) (hd : 0 ≤ d)
    (ha : 1/2 ≤ a) (neutral : r*(d+r) ≤ 2) (trial : s*(d+s) = 1) :
    0.08 < a + s - r := by
  have lo : 2 ≤ d+2*s := by
    by_contra! bad
    have h : 0 ≤ d+2*s := by linarith
    nlinarith only [trial, bad, sq_nonneg d, mul_le_mul_of_nonneg_right bad.le h]
  have inc : 2 < (s+0.42)*(d+(s+0.42)) := by nlinarith only [lo, trial]
  have smaller : r < s+0.42 := by
    by_contra! large
    have h1 : 0 ≤ d+(s+0.42) := by linarith
    have h2 : d+(s+0.42) ≤ d+r := by linarith
    exact (not_lt_of_ge ((mul_le_mul large h2 h1 hr).trans neutral)) inc
  linarith

assert_no_sorry ratios
assert_no_sorry signs
assert_no_sorry symmetric
assert_no_sorry transfer
end ReciprocalSeam.TripleBalance
