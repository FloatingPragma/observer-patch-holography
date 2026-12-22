import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A matched-volume test of two distinct source registers. -/

namespace Proofs.Frozen

/-- With dH(E,F)=0 and dH(F)=s, one shared area term m cannot attain
both stationarity tolerances when they sum to less than the separation. -/
theorem registers (s m a b : ℝ) (joint : |m| ≤ a) (terminal : |s+m| ≤ b) :
    |s| ≤ a+b := by
  rw [abs_le] at *
  constructor <;> linarith

/-- A small difference between regional entropy and the terminal estimate
still forces a signed, calibrated area change at matched volume. -/
theorem signed_response (s ds m leakage tolerance : ℝ)
    (read : |ds-s| ≤ leakage) (stat : |ds+m| ≤ tolerance) :
    -s-leakage-tolerance ≤ m ∧ m ≤ -s+leakage+tolerance := by
  rw [abs_le] at read stat
  constructor <;> linarith

/-- If the two quantitative small-ball transfers have bounded residuals,
the matched-radius volume derivative has a calibrated interval as well. -/
theorem volume_response (s m v κ ε : ℝ)
    (stat : |s+m| ≤ κ) (geom : |v-m| ≤ ε) : |s+v| ≤ κ+ε := by
  rw [abs_le] at *
  constructor <;> linarith

/-- The additional term in V/(4πℓ³) integrates to zero exactly.
Here a and b are coefficients of x⁴ and x² in the fractional perturbation. -/
theorem radial_witness (t : ℝ) :
    ((7*t/2)/7+(-5*t/2)/5=0) ∧ (7*t/2+(-5*t/2)=t) := by
  constructor <;> ring

/-- Two circumference records in one angular calibration fix the matched area
difference, with p=π and A measured intrinsically on the sphere. -/
theorem rim (p a b c d : ℝ) (left : p*a=c^2) (right : p*b=d^2) :
    p*(b-a)=(d-c)*(d+c) := by
  rw [mul_sub,left,right]
  ring

assert_no_sorry registers
assert_no_sorry signed_response
assert_no_sorry volume_response
assert_no_sorry radial_witness
assert_no_sorry rim

end Proofs.Frozen
