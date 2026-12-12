import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The placement of the local costs, the current and the
non-wrapping Fourier identity are explained in NOTE.md. -/
namespace ReciprocalSeam.Disk.Moment
set_option autoImplicit false

/-- Replace the raw moment by a bilinear of adjacent accumulated
streams. Here i is the raw moment change and b the skew contraction.
a and c are the adjacent field products. -/
theorem adjacent (i b z a c : ℝ) (balance : 648*i = -b+6*z)
    (difference : 3*(c-a) = -z) :
    648*((i+c/36)-a/36) = -b := by
  linear_combination balance + 6*difference

def conserved (s u v : ℝ) : ℝ := u^2+v^2-2*s*u*v

/-- A scalar mode of the cumulative electric history obeys this
recurrence with s = cos θ. Apply separately to real and imaginary parts. -/
theorem invariant (s u v : ℝ) :
    conserved s v (2*s*v-u) = conserved s u v := by
  unfold conserved
  ring

/-- The second difference of a product at two neighbouring records. -/
theorem product (s u v f : ℝ) (initial : conserved s u v = f^2/9) :
    (2*s*u-v)*u - 2*u*v + v*(2*s*v-u) =
      2*((1+s)*(u-v)^2 - f^2/9) := by
  unfold conserved at initial
  linear_combination -2*initial

/-- Cancel the oscillating term. d is |grad λ|²/(1-λ/36),
z the stream now, f the original stream, b the product second difference. -/
theorem transport (d s z f b : ℝ)
    (change : b = 2*((1+s)*z^2/9 - f^2/9)) :
    d*(1+s)/2*z^2/972-d*b/432 = d*f^2/1944 := by
  rw [change]
  ring

/-- Unique propagation of the forward difference from the second
difference and a time-symmetric launch. -/
theorem quadratic (y : ℕ → ℝ) (rate : ℝ)
    (start : y 1 = y 0 + 2*rate)
    (accel : ∀ n, y (n+2) - 2*y (n+1) + y n = 2*rate) (n : ℕ) :
    y n = y 0 + n*(n+1:ℝ)*rate ∧
    y (n+1) = y 0 + (n+1:ℝ)*(n+2:ℝ)*rate := by
  induction n with
  | zero =>
    constructor
    · simp
    · rw [Nat.cast_zero, start]
      ring
  | succ n ih =>
    rw [Nat.cast_succ]
    constructor
    · rw [ih.2]
      ring
    · change y (n+2) = _
      linear_combination accel n + 2*ih.2 - ih.1

/-- At a positive age, averaging the two neighbouring moments
recovers the integer-centred square law. -/
theorem centred (y0 rate n : ℝ) :
    ((y0 + n*(n+1)*rate) + (y0 + (n-1)*n*rate))/2 =
    y0 + n^2*rate := by ring

/-- Two different entropy changes demand different products of area
density and volume change. A common volume can fit only up to a residual. -/
theorem common (a b sa sb ea eb u : ℝ)
    (left : a*(sa-ea) = 2*u) (right : b*(sb-eb) = 2*u) :
    a*sa-b*sb = a*ea-b*eb := by
  linear_combination left-right

/-- Finite-pitch loss of squared speed. The symbol identity uses
the three half-angle sine squares, whose product is p. -/
theorem loss (l p k v : ℝ)
    (lo : 0 < l) (hi : l ≤ 9) (product0 : 0 ≤ p)
    (product1 : 1728*p ≤ l^3)
    (symbol : k = 6*l - (3/4)*l^2 + 16*p)
    (speed : 36*l*(1-l/36)*v = k) :
    7*l/72 ≤ 1-6*v ∧ 1-6*v ≤ 7*l/54 := by
  have pos : 0 < 6*l*(1-l/36) := by
    exact mul_pos (by linarith) (by linarith)
  have h : 0 ≤ l^3 := by nlinarith [mul_nonneg lo.le (sq_nonneg l)]
  constructor
  · apply le_of_mul_le_mul_left _ pos
    linarith
  · apply le_of_mul_le_mul_left _ pos
    linarith [mul_le_mul_of_nonneg_right hi (sq_nonneg l)]

/-- Constant-factor bound on the flux correction by accumulated
electric differences, without applying the inverse field kernel. -/
theorem localBound (l r : ℝ) (lo : 0 ≤ l) (hi : l ≤ 9)
    (lower : 7*l/72 ≤ r) (upper : r ≤ 7*l/54) :
    15/16 ≤ (1+r)*(1-l/18) ∧ (1+r)*(1-l/18) ≤ 25/21 := by
  have pos : 0 ≤ 1-l/18 := by linarith
  constructor
  · nlinarith [mul_le_mul_of_nonneg_right lower pos, mul_le_mul_of_nonneg_right hi lo]
  · nlinarith [mul_le_mul_of_nonneg_right upper pos, sq_nonneg (7*l-36)]

assert_no_sorry localBound
assert_no_sorry loss
assert_no_sorry adjacent
assert_no_sorry invariant
assert_no_sorry product
assert_no_sorry transport
assert_no_sorry quadratic
assert_no_sorry centred
assert_no_sorry common
end ReciprocalSeam.Disk.Moment
