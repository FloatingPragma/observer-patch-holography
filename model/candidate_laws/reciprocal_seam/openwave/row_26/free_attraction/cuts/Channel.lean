import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Local front propagation and subtraction of optical reference energies. -/

namespace OPH.ReciprocalSeam.Cuts

/-- At a fresh interior ring only the preceding ring is marked. -/
theorem front_step (A x : ℝ) (area : 0 < A) :
    (1/3 : ℝ)^2 * (2*A) * x / A = (2/9)*x := by
  field_simp
  ring

/-- Each new ring gives one more factor of 2/9. -/
theorem first_arrival (front : ℕ → ℝ) (opened : front 0 = 1)
    (step : ∀ i, front (i+1) = 2/9 * front i) (n : ℕ) :
    front n = (2/9)^n := by
  induction n with
  | zero => simpa using opened
  | succ n ih => rw [step, ih, pow_succ, mul_comm]

/-- Four gaps remove the bulk density and both independent cap calibrations. -/
theorem four_channel (x y z u r d a b c e : ℝ) :
    ((x+r*d+a+b)+(y+(r+2)*d+c+e)
      -(z+(r+1)*d+c+b)-(u+(r+1)*d+a+e)) = x+y-z-u := by ring

/-- The sign and full magnitude of the paired energy increment when the
    independent derivation gives a negative reciprocal energy. -/
theorem gap_gain (C r : ℝ) (hr : 0 < r) :
    -C/(r+1) - -C/r = C/(r*(r+1)) := by
  field_simp
  ring

theorem mixed_difference (C r : ℝ) (hr : 0 < r) :
    -C/r + -C/(r+2) - 2*(-C/(r+1)) = -2*C/(r*(r+1)*(r+2)) := by
  field_simp
  ring

theorem gain_error (a b C e r : ℝ) (hr : 0 < r)
    (left : |a - -C/r| ≤ e/r^3)
    (right : |b - -C/(r+1)| ≤ e/(r+1)^3) :
    |b-a-C/(r*(r+1))| ≤ e/r^3 + e/(r+1)^3 := by
  rw [← gap_gain C r hr]
  rw [abs_le] at *
  constructor <;> linarith

assert_no_sorry front_step
assert_no_sorry first_arrival
assert_no_sorry four_channel
assert_no_sorry gap_gain
assert_no_sorry mixed_difference
assert_no_sorry gain_error

end OPH.ReciprocalSeam.Cuts
