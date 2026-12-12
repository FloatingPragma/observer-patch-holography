import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of a local electric meter, opposite clocks and a common elapsed interval. -/
namespace OPH.ReciprocalSeam.ProperFrequency

/-- Each field with a fixed divergence differs from its minimum by
a transverse field. Apply the resulting orthogonality to both minima. -/
theorem seam_meter {u v w s a b : ℝ}
    (h₁ : u + s*a - w = 0) (h₂ : w + s*b - v = 0) :
    (u-v)/108 = -s*(a+b)/108 := by
  linarith

/-- Orientation and polarity readings on one common phase branch. -/
theorem four_fringe (z t r h : ℝ) :
    ((z+t*r+h)+(z+t*r-h)-(z-t*r-h)-(z-t*r+h))/4 = t*r := by
  ring

/-- The same event pair cancels detector origins. A lapse-only
interpretation with fixed clock calibrations requires this equality. -/
theorem common_time (a b c d α β s t : ℝ) :
    ((a+α*t)-a)*((b+β*s)-b) = ((c+β*t)-c)*((d+α*s)-d) := by
  ring

/-- The three distinct axes of the six directions average away a traceless
quadratic form. Opposite axes give exactly the same reading. -/
theorem average (a b x y u : ℝ) (h : u^2 = 3) :
    let Q := fun X Y : ℝ => a*(X^2-Y^2) + 2*b*X*Y
    Q x y + Q ((x-u*y)/2) ((u*x+y)/2) +
    Q ((x+u*y)/2) ((-u*x+y)/2) = 0 := by
  dsimp
  linear_combination (-a*(x^2-y^2)/2-b*x*y)*h

assert_no_sorry seam_meter
assert_no_sorry four_fringe
assert_no_sorry common_time
assert_no_sorry average

end OPH.ReciprocalSeam.ProperFrequency
