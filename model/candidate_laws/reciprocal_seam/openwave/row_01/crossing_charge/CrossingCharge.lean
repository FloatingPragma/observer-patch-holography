import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith

/-! Counting an electrical response on a two-alternative quiet crossing.
The executable checks the balanced write and its clean projection on all
blank columns. The first theorem uses the matrix element of a vacuum-fixing
unitary turn on the weak stock. Its modulus is at most one. -/
namespace ReciprocalSeam.CrossingCharge

/-- The receiver sees half the turn's imaginary quadrature. The total
probability of failed blank recovery is (1−Re u)/4 for the two-path pointer.
A nonzero imaginary quadrature requires a positive disturbance. -/
theorem retained_signal_bound (u : ℂ) (bounded : Complex.normSq u ≤ 1) :
    (u.im / 2)^2 ≤ 2 * ((1 - u.re) / 4) - 4 * ((1 - u.re) / 4)^2 := by
  rw [Complex.normSq_apply] at bounded
  nlinarith

/-- If blank recovery is certain, this staged pointer has no Y signal. -/
theorem certain_return (u : ℂ) (bounded : Complex.normSq u ≤ 1)
    (clean : (1 - u.re) / 4 = 0) : u.im = 0 := by
  have h := retained_signal_bound u bounded
  rw [clean] at h
  nlinarith [sq_nonneg u.im]

/-- A mixture on the charges −1 and 0 has second moment equal to the
occupation weight of the charged outcome. A sharp value at the same mean
has a smaller square for every nontrivial weight. -/
theorem distinguished_square (p : ℝ) (hp : 0 < p) (hp' : p < 1) :
    (-p)^2 < p := by
  nlinarith [mul_pos hp (sub_pos.mpr hp')]

end ReciprocalSeam.CrossingCharge
