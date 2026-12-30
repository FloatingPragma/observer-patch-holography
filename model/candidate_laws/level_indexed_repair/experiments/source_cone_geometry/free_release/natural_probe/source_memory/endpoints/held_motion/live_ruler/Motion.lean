import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.SurveyedMotion

/-- Positions at either side of the central record lie in the positive
half-space of the inward unit normal. Their signed secant acceleration is
positive for every choice of positive local waiting intervals. -/
theorem inward_secants (x y u v : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hu : 0 < u) (hv : 0 < v) : 0 < 2 * (x / u + y / v) / (u + v) := by
  positivity

/-- If the direction to the source were in the span of the two flight
chords, the Gram determinant of those three vectors would vanish.
A, B = squared chord lengths, C = mutual dot product; x,y,z give the
three dot products involving the source. -/
theorem source_in_plane (A B C x y z s t : ℝ)
    (hx : x = s*A+t*C) (hy : y = s*C+t*B) (hz : z = s*x+t*y) :
    A*B*z + 2*C*x*y - A*y^2 - B*x^2 - z*C^2 = 0 := by
  rw [hz, hx, hy]
  ring

assert_no_sorry inward_secants
assert_no_sorry source_in_plane
end OPH.SurveyedMotion
