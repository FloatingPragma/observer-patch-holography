import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional algebra on one sphere. The Rayleigh and trace inequalities,
Einstein constraint and instrument calibration are external hypotheses. -/
namespace Spindle.Optics

/-- Clear the Robin term using the harmonic bound on the trace.
Here b bounds each squared unit-profile response times the wall gain. -/
theorem transfer (l beta D S trace b : ℝ)
    (hl : 0 < l) (hb : 0 ≤ beta) (harmonic : l*trace ≤ D)
    (project : (l+beta)*S*b ≤ D+beta*trace) :
    l*S*b ≤ D := by
  have h := mul_le_mul_of_nonneg_left harmonic hb
  have k := mul_le_mul_of_nonneg_left project hl.le
  apply le_of_mul_le_mul_left _ (show 0 < l+beta by linarith)
  linarith

/-- If each calibrated reading obeys the bound then so does any
convex combination, independently on each angular component. -/
theorem either (x y r cost a : ℝ)
    (ha : 0 ≤ a) (hx : a*x^2 ≤ cost) (hy : a*y^2 ≤ cost)
    (hr : 0 ≤ r) (hs : r ≤ 1) : a*(r*x+(1-r)*y)^2 ≤ cost := by
  have t := mul_nonneg (mul_nonneg (mul_nonneg ha hr) (sub_nonneg.mpr hs))
    (sq_nonneg (x-y))
  linarith [mul_le_mul_of_nonneg_left hx hr,
    mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr hs)]

/-- The missing reading is the boundary term. All quantities
may denote averages over the same finite set of paired cuts. -/
theorem optical (floor K F mass change : ℝ)
    (bound : floor ≤ K) (improvement : mass = K-F/3)
    (constraint : change = -4*mass) :
    4*floor ≤ -change+4*F/3 ∧ (F < 3*floor → change < 0) := by
  constructor
  · linarith
  · intro h
    linarith

/-- The monopole solution r²+3t² at its central time has
negative integrated improved energy per solid angle. -/
theorem missed (z : ℝ) :
    2*z^2/5-2*z^2/3 = -4*z^2/15 := by ring

assert_no_sorry transfer
assert_no_sorry either
assert_no_sorry optical
assert_no_sorry missed
#print axioms optical
end Spindle.Optics
