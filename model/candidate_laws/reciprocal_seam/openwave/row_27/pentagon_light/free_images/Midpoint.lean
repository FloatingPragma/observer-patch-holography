import Mathlib.Algebra.GroupWithZero.Commute
import Mathlib.Algebra.Ring.Commute
import Mathlib.Data.Nat.Init
import Mathlib.Tactic.Abel
import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

/-! Exact midpoint identity for the finite c2 recurrence.
The ring may be an operator ring. No diagonalization, inverse of a sine,
inner product, or assumption that all operators commute is needed. -/

namespace ReciprocalSeam.Midpoint

set_option autoImplicit false

variable {R : Type*} [Ring R]

/-- S₀ = 0, S₁ = 1. On an eigenvalue cos θ this is sin(nθ)/sin θ
when the denominator is nonzero. -/
def S (M : R) : ℕ → R
  | 0 => 0
  | 1 => 1
  | n + 2 => 2 * (S M (n + 1) * M) - S M n

/-- The corresponding cosine recurrence. -/
def C (M : R) (n : ℕ) : R := S M (n + 1) - S M n * M

theorem sine_step (M : R) (n : ℕ) :
    S M (n+2) = 2 * (S M (n+1) * M) - S M n := by
  rw [S]

theorem cosine_zero (M : R) : C M 0 = 1 := by
  simp [C, S]

theorem cosine_one (M : R) : C M 1 = M := by
  simp [C, S, two_mul]

theorem cosine_step (M : R) (n : ℕ) :
    C M (n+2) = 2 * (C M (n+1) * M) - C M n := by
  unfold C
  rw [sine_step M (n+1), sine_step M n]
  simp only [two_mul, add_mul, sub_mul, mul_assoc]
  abel

/-- A product identity following the same two-step rule at the second index. -/
theorem addition (M : R) (k n : ℕ) :
    S M (k + n) = S M k * C M n + C M k * S M n := by
  induction n using Nat.twoStepInduction with
  | zero => simp [cosine_zero, S]
  | one =>
    rw [cosine_one, show S M 1 = 1 by rfl, C]
    noncomm_ring
  | more n hn hn' =>
    rw [← Nat.add_assoc k n 2, sine_step M (k+n), Nat.add_assoc k n 1,
        hn', hn, cosine_step, sine_step M n]
    simp only [two_mul, add_mul, mul_add, mul_sub, mul_assoc]
    abel

theorem commute_sine {M X : R} (h : Commute X M) (n : ℕ) :
    Commute X (S M n) := by
  induction n using Nat.twoStepInduction with
  | zero => exact Commute.zero_right X
  | one => exact Commute.one_right X
  | more n hn hn' =>
    rw [S, two_mul]
    have product := hn'.mul_right h
    exact (product.add_right product).sub_right hn

/-- For a finite propagator M = I - D/2, the even-time sine factor splits
into two half-time propagators. This includes every zero mode. -/
theorem half_step (M : R) (k : ℕ) :
    S M (2*k) = 2 * (S M k * C M k) := by
  have h := (commute_sine (Commute.refl M) k).symm
  have hC : Commute (S M k) (C M k) :=
    (commute_sine h (k+1)).sub_right ((Commute.refl _).mul_right h)
  rw [two_mul, addition, ← hC.eq, two_mul]

assert_no_sorry sine_step
assert_no_sorry cosine_zero
assert_no_sorry cosine_one
assert_no_sorry cosine_step
assert_no_sorry addition
assert_no_sorry commute_sine
assert_no_sorry half_step

end ReciprocalSeam.Midpoint
