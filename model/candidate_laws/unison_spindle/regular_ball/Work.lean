import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra behind the finite energy and travel tests. Instrument calibration,
spectral bounds, numerical comparisons and physical assignments are external. -/
namespace Spindle.Work

/-- The discrete unforced evolution keeps the positive quadratic. -/
theorem free (x p a : ℝ) :
    let u := p-a*x
    let y := x+a*u
    (1-a^2/4)*u^2 + (y-a*u/2)^2 = (1-a^2/4)*p^2 + (x-a*p/2)^2 := by
  dsimp
  ring

/-- Any second coordinate and any nonnegative extra energy only add cost. -/
theorem tangent (a p d b x extra : ℝ)
    (hd : 0 ≤ d) (hb : 0 ≤ b) (he : 0 ≤ extra) :
    d*(2*a*p-a^2) ≤ d*p^2+b*x^2+extra := by
  nlinarith [mul_nonneg hd (sq_nonneg (p-a)), mul_nonneg hb (sq_nonneg x)]

/-- A positive gap at both prices suffices for one fixed mixture. -/
theorem mixture (d x y r : ℝ) (hx : x < d) (hy : y < d)
    (hr : 0 ≤ r) (hs : r ≤ 1) : r*x + (1-r)*y < d := by
  rcases le_total x y with h | h
  · nlinarith
  · nlinarith

/-- Positive Robin coefficient, only angular degrees above zero.
All integrals here are in the unit ball or on its boundary. -/
theorem volume (kin grad weighted field trace robin D : ℝ)
    (bound : weighted+2*field ≤ kin+grad) (ht : 0 ≤ trace)
    (hr : 0 ≤ robin) (improved : 4*D = weighted/2+field-trace/3) :
    4*D ≤ (kin+grad+robin*trace)/2 := by
  linarith [mul_nonneg ht hr]

/-- A common squared mass cancels from the angular frequency difference. -/
theorem slow (one two v a b mass : ℝ)
    (h1 : a^2 = mass+v^2*one) (h2 : b^2 = mass+v^2*two)
    (gap : 6.78 ≤ two-one) (phases : b^2-a^2 ≤ 3.159) :
    v < 0.683 := by
  have bound : v^2*6.78 ≤ 3.159 := by
    linarith [mul_le_mul_of_nonneg_left gap (sq_nonneg v)]
  nlinarith

/-- Taking the dipole trial function in the quadrupole problem,
the spectral gap grows if the normalized ratio is at most 2.6. -/
theorem increasing (a b beta : ℝ)
    (ha : 0 < a) (order : a ≤ b) (ratio : b ≤ 2.6*a) :
    0 < b*(a+beta^2-beta-2)-a*(b+beta^2-beta-6) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr order) (sq_nonneg (beta-1/2))]

assert_no_sorry free
assert_no_sorry tangent
assert_no_sorry mixture
assert_no_sorry volume
assert_no_sorry slow
assert_no_sorry increasing
#print axioms tangent
#print axioms slow

end Spindle.Work
