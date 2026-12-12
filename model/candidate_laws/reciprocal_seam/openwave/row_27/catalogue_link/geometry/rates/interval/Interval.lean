import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Interval
set_option autoImplicit false

/-- At each comparison the cut translation commutes through the free step
    up to one scalar r. Disjoint booked writes can be absorbed in F. -/
theorem continuous {M : Type} [Monoid M] (F : ℕ → M) (T r : M)
    (step : ∀ n, F n * T = r * T * F n)
    (central : ∀ n, F n * r = r * F n)
    (G : ℕ → M) (base : G 0 = 1) (more : ∀ n, G (n+1) = F n * G n)
    (n : ℕ) : G n * T = r^n * T * G n := by
  induction n with
  | zero => simp [base]
  | succ n ih =>
    have h : F n * r^n = r^n * F n := (Commute.pow_right (central n) n).eq
    rw [more, mul_assoc, ih, ← mul_assoc, ← mul_assoc, h, mul_assoc _ (F n) T,
        step, pow_succ]
    simp only [mul_assoc]

theorem cut_rate (m q : ℝ) (neutral : q=0) :
    -(2*q+m)/108 = -m/108 := by rw [neutral]; ring

theorem ratio (n k u v : ℝ) :
    (v-3*n/108)-(v-3*k/108) = 3/4*((u-4*n/108)-(u-4*k/108)) := by ring

assert_no_sorry continuous
assert_no_sorry cut_rate
assert_no_sorry ratio
end ReciprocalSeam.Interval
