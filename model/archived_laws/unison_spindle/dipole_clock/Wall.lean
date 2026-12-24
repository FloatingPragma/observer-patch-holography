import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite implications for the Spindle comparisons.
The detector calibration, radial geometry, differential identities
and numerical bounds remain external hypotheses. -/
namespace Spindle.Wall

/-- Invert the projection of the quadrupole along the dipole. -/
theorem midpoint (v z m parallel vz : ℝ)
    (component : v = m + z*parallel/3) (radial : vz = 4*parallel/3) :
    v - z*vz/4 = m := by
  rw [component, radial]
  ring

/-- The cubic difference fixes the positive half length independent of brightness. -/
theorem cubic (a b g p q y : ℝ)
    (dipole : p = 2*g*a) (nonzero : p ≠ 0)
    (third : y = g*(5*a^3 - 3*a*(a^2+q)))
    (other : y = p*(b^2-3*q/2)) (ha : 0 < a) (hb : 0 < b) : a = b := by
  have h : p*(a^2-3*q/2) = y := by rw [dipole, third]; ring
  have he := mul_left_cancel₀ nonzero (h.trans other)
  nlinarith

/-- Closing records at an origin two writes apart. No remote epoch. -/
theorem return_distance (a b d v : ℝ)
    (window : a + b ≤ 2) (speed : 0 ≤ v)
    (outward : d ≤ v*a) (inward : d ≤ v*b) : d ≤ v := by
  linarith [mul_le_mul_of_nonneg_left window speed]

/-- Drift cancels an arbitrary initial coordinate. -/
theorem drift (g g' x x' m m' k h p : ℝ)
    (old : g = k*x+m) (next : g' = k*x'+m') (move : x' = x+h*p) :
    g' - g - (m' - m) - h*k*p = 0 := by
  rw [old, next, move]
  ring

/-- The boundary correction cancels the outward derivative of the conformal factor. -/
theorem robin (y normal beta b : ℝ) (flat : normal + beta*y = 0) :
    (normal + 2*b*y) + ((2-6*b)/3 + beta - 2/3)*y = 0 := by
  linarith

/-- Independent amplitude and ordinary normal response would determine b. -/
theorem distinguish (x y beta b c : ℝ) (signal : x ≠ 0)
    (h : beta*y = (beta-2*b)*x) (k : beta*y = (beta-2*c)*x) : b = c := by
  have e := mul_right_cancel₀ signal (h.symm.trans k)
  linarith

/-- Endpoint affine derivative of the area distance of the pencil. -/
theorem beam (b rate : ℝ) (atWall : rate = 2*b) :
    1 - 2*rate = 1 - 4*b := by linarith

/-- The illustrative growing metric has strictly positive null convergence.
Here u is the radial projection of a spatial unit direction times the radius. -/
theorem null_convergence (b slope u : ℝ) (level : 1/20 ≤ b)
    (slow : slope ≤ 1/100) (rising : 0 ≤ slope) (direction : -1 ≤ u) :
    0 < 2*b + 4*slope*u := by
  linarith [mul_le_mul_of_nonneg_left direction rising]

assert_no_sorry midpoint
assert_no_sorry cubic
assert_no_sorry return_distance
assert_no_sorry drift
assert_no_sorry robin
assert_no_sorry distinguish
assert_no_sorry beam
assert_no_sorry null_convergence
#print axioms cubic
#print axioms robin
#print axioms null_convergence
end Spindle.Wall
