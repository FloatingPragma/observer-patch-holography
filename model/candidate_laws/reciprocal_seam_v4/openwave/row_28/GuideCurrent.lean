import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for the proposed return kernel. Input W stores
the real part on nonnegative lags. Opposite lags are conjugates, so a
symmetric sum counts positive real parts twice, including Re W₁ = −1/4.
The identification with a measured kernel and any limit are separate. -/

namespace ReciprocalSeam.GuideCurrent

variable (C W : ℕ → ℝ)

structure Kernel : Prop where
  initial : C 0 = 1
  next (j : ℕ) : C (j+1) = C j * (2*(j:ℝ)+1) / (2*j+2)
  zero : W 0 = 1
  one : W 1 = -1/4
  even (j : ℕ) : W (2*(j+1)) = -C (j+1)^2 / (2*(2*(j:ℝ)+1))
  odd (j : ℕ) : W (2*(j+1)+1) = -C (j+1)^2 / (2*(2*(j:ℝ)+4))

/-- A pair starts at 2k for k = j+1. -/
theorem pair (h : Kernel C W) (j : ℕ) :
    -2 * (W (2*(j+1)) + W (2*(j+1)+1)) =
      C j * C (j+1) - C (j+1) * C (j+2) := by
  rw [h.even j, h.odd j, h.next (j+1), h.next j, Nat.cast_add, Nat.cast_one]
  field_simp
  ring

/-- The symmetric total for all lags of magnitude at most 2m+1. -/
theorem total (h : Kernel C W) (m : ℕ) :
    W 0 + 2 * ∑ j ∈ Finset.range (2*m+1), W (j+1) = C m * C (m+1) := by
  induction m with
  | zero =>
    simp only [Nat.mul_zero, Nat.zero_add, Finset.sum_range_one, h.zero, h.one,
      h.next 0, h.initial, Nat.cast_zero]
    ring
  | succ m ih =>
    rw [show 2*(m+1)+1 = (2*m+1+1)+1 by omega, Finset.sum_range_succ,
      Finset.sum_range_succ, show 2*m+1+1 = 2*(m+1) by omega]
    have step := pair C W h m
    calc
      _ = (W 0 + 2 * ∑ j ∈ Finset.range (2*m+1), W (j+1)) -
          (-2 * (W (2*(m+1)) + W (2*(m+1)+1))) := by ring
      _ = _ := by rw [ih, step]; ring

/-- Pair the shifted antisymmetric kernel with arbitrary real test samples. -/
private theorem strip (f : ℤ → ℝ) (a : ℤ) (n : ℕ) :
    (∑ j ∈ Finset.range (n+1), (f (a+j-1) - f (a+j+1))) =
      f (a-1) + f a - f (a+n) - f (a+n+1) := by
  induction n with
  | zero =>
    simp only [Nat.zero_add, Finset.sum_range_one, Nat.cast_zero, add_zero]
    ring
  | succ n ih =>
    rw [Finset.sum_range_succ, ih,
      show a + ((n+1:ℕ):ℤ) - 1 = a+n by omega,
      show a + ((n+1:ℕ):ℤ) = a+n+1 by omega]
    ring

/-- Sum the translates through −R,…,R of the kernel with weight +1
at lag −1 and −1 at lag +1. Only the four boundary terms survive
(the two middle terms cancel each other as well for R=0). -/
theorem shell (f : ℤ → ℝ) (R : ℕ) :
    (∑ j ∈ Finset.range (2*R+1),
      (f (-(R:ℤ)+j-1) - f (-(R:ℤ)+j+1))) =
      f (-(R:ℤ)-1) + f (-(R:ℤ)) - f R - f ((R:ℤ)+1) := by
  rw [strip, show -(R:ℤ)+((2*R:ℕ):ℤ) = R by omega]

assert_no_sorry pair
assert_no_sorry total
assert_no_sorry shell

end ReciprocalSeam.GuideCurrent
