import Mathlib.Data.Nat.Init
import Mathlib.Tactic.Abel
import Mathlib.Util.AssertNoSorry

/-!
The receiver integrates successive measured magnetic increments twice.
The recurrence applies to arbitrary finite matrices. The positive-weight
frequency estimate and identification of the optical cone are analytic.
-/

namespace ReciprocalSeam.Differential
set_option autoImplicit false

variable {R : Type*} [Ring R]

/-- Sine propagator, with D the finite c2 wave operator. -/
def sine (D : R) : ℕ → R
  | 0 => 0
  | 1 => 1
  | n+2 => (2-D) * sine D (n+1) - sine D n

/-- The measured magnetic sequence, divided by three. -/
def magnetic (D : R) : ℕ → R
  | 0 => 0
  | 1 => -D
  | n+2 => (2-D) * magnetic D (n+1) - magnetic D n

/-- Sum the record up to and including this appointment. -/
def first (D : R) : ℕ → R
  | 0 => 0
  | n+1 => first D n + magnetic D (n+1)

/-- Sum the first primitive strictly before this appointment. -/
def second (D : R) : ℕ → R
  | 0 => 0
  | n+1 => second D n + first D n

theorem difference (D : R) (n : ℕ) :
    magnetic D n = -D * sine D n := by
  induction n using Nat.twoStepInduction with
  | zero => simp [magnetic, sine]
  | one => simp [magnetic, sine]
  | more n a b =>
    rw [magnetic, sine, a, b]
    simp only [sub_mul, two_mul, mul_sub, mul_add, neg_mul, mul_neg]
    abel

theorem single (D : R) (n : ℕ) :
    first D n = sine D (n+1) - sine D n - 1 := by
  induction n with
  | zero => simp [first, sine]
  | succ n ih =>
    rw [first, ih, difference, show sine D (n+2) = (2-D) * sine D (n+1) - sine D n by rfl]
    simp only [sub_mul, two_mul, neg_mul]
    abel

theorem primitive (D : R) (n : ℕ) :
    second D n + n • (1:R) = sine D n := by
  induction n with
  | zero => simp [second, sine]
  | succ n ih =>
    rw [second, single, succ_nsmul]
    conv_rhs => rw [← add_sub_cancel_right (sine D (n+1)) (sine D n)]
    rw [← ih]
    abel

assert_no_sorry difference
assert_no_sorry single
assert_no_sorry primitive
end ReciprocalSeam.Differential
