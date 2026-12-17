import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.ReachClock

/-- A passage from a to b rules out a single common move implementing
both the advanced arm a and the pending arm b. -/
theorem no_uniform_move {R : Type*} [Mul R] [Zero R]
    (s u : R → R) (a b : R)
    (sm : ∀ x y, s (x*y) = s x * s y)
    (um : ∀ x y, u (x*y) = u x * u y)
    (sz : s 0 = 0) (uz : u 0 = 0)
    (inj : Function.Injective u) (comm : ∀ x, u (s x) = s (u x))
    (disjoint : a*b = 0) (passage : a*s b ≠ 0) :
    ¬ (u a = s a ∧ u b = b) := by
  rintro ⟨ha,hb⟩
  apply passage
  apply inj
  rw [um, ha, comm, hb, ← sm, disjoint, sz, uz]

/-- If two contractions are approximated with errors e and f, the
product error bounds the square root of the measured passage rate. -/
theorem margin (rate size e f : ℝ) (hs : 0 ≤ size)
    (h : rate ≤ size^2) (hr : (12499:ℝ)/100000 < rate)
    (bound : size ≤ e + f) : (1767:ℝ)/10000 < e ∨ (1767:ℝ)/10000 < f := by
  by_contra! both
  have h1 : size ≤ (3534:ℝ)/10000 := by linarith
  nlinarith [mul_nonneg hs (sub_nonneg.mpr h1)]

/-- The local frequency follows by subtracting the occupied outer arms. -/
theorem centre (home a b c : ℝ) (total : home + a + b + c = 1) :
    home = 1 - a - b - c := by linarith

/-- Two disjoint binary flags cannot both answer one on the same record. -/
theorem conflict (a b : ℝ) (joint : a+b ≤ 1) (ha : a = 1) (hb : b = 1) :
    False := by linarith

/-- Multiplication of the two phase factors for orthogonal arm sums,
without assuming the ambient algebra commutes. -/
theorem two_sides {R : Type*} [Ring R] (x y : R) (empty : x*y = 0) :
    (1+x)*(1+y) = 1+x+y := by
  rw [mul_add, mul_one, add_mul, one_mul, empty, add_zero]

assert_no_sorry no_uniform_move
assert_no_sorry margin
assert_no_sorry centre
assert_no_sorry conflict
assert_no_sorry two_sides

end ReciprocalSeamV4.ReachClock
