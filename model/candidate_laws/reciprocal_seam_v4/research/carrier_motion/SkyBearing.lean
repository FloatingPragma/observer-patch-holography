import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed first arrivals, staggered field transfer and an extent comparison. -/
namespace ReciprocalSeamV4.SkyBearing

/-- One face pays this seam's share of the magnetic change. Half the
electric change belongs to it. The remainder crosses to the other face. -/
theorem flux (e y f g : ℝ) (step : y-e=(f-g)/3) :
    (y^2-e^2)/4 - (e+y)*f/6 = -(e+y)*(f+g)/12 := by
  linear_combination (e+y)/4 * step

/-- A boundary seam belongs to one face. -/
theorem boundary (e y f : ℝ) (step : y-e=f/3) :
    (y^2-e^2)/2 - (e+y)*f/6 = 0 := by
  linear_combination (e+y)/2 * step

/-- The two incoming face transfers at the first active step. -/
theorem incoming (f : ℝ) (size : f^2=1/81) :
    (f/3)*f/12=1/2916 := by
  linear_combination size/36

/-- Opposite faces at a neighbouring triangle. -/
theorem opposite (x y z : ℝ) :
    ((y+z-x)+y+z)/3 - (x+y+z)/3 = (x+y+z)/3-x := by ring

/-- A common shift of all three arm delays leaves their planar differences unchanged. -/
theorem elevation (a b c s : ℝ) :
    (a+s)-((a+s)+(b+s)+(c+s))/3 = a-(a+b+c)/3 := by ring

/-- Unit material arms with the given Gram entries have these planar distances. -/
theorem plane (x y z g : ℝ) (sheet : x+y+z=0) :
    x^2+y^2+z^2-2*g*(x*y+y*z+x*z) =
    (1+g)/2*(3*x^2+(y-z)^2) := by
  linear_combination ((1-g)*(y+z)-(1+3*g)*x)/2 * sheet

/-- Squared distance for sorted endpoints. -/
theorem extent (y z u v : ℝ) :
    ((y-z-(u-v))^2+(y+z-(u+v))^2)/2=(y-u)^2+(z-v)^2 := by ring

theorem crossing (y z u v : ℝ) :
    ((y-z-(u+v))^2+(y+z-(u-v))^2)/2=((y-u)^2+(z-v)^2)+4*z*v := by ring

theorem onset (p y z : ℝ) (hz : 0 ≤ z) :
    max ((5+p+y-z)/2) ((5+p+y+z)/2) = (5+p+y+z)/2 := by
  apply max_eq_right
  linarith

theorem average (p y z : ℝ) :
    (((5+p+y-z)/2)+((5+p+y+z)/2))/2 = (5+p+y)/2 := by ring

theorem signed (a b : ℝ) : (-a)*(-b)*(-a-b) = -(a*b*(a+b)) := by ring

theorem later (t u v x y z : ℝ) (hz : 0 ≤ z) :
    max (t+u*x+v*(y-z)) (t+u*x+v*(y+z)) = t+u*x+v*y+|v| * z := by
  rcases le_total 0 v with h | h
  · rw [abs_of_nonneg h, max_eq_right]
    · ring
    · linarith [mul_nonneg h hz]
  · rw [abs_of_nonpos h, max_eq_left]
    · ring
    · linarith [mul_nonpos_of_nonpos_of_nonneg h hz]

theorem twoCircles (v k : ℝ) :
    (k*|v| - k*v)*(k*|v| + k*v) = 0 := by
  rcases le_total 0 v with h | h
  · rw [abs_of_nonneg h]
    ring
  · rw [abs_of_nonpos h]
    ring

assert_no_sorry later
assert_no_sorry twoCircles
assert_no_sorry flux
assert_no_sorry boundary
assert_no_sorry incoming
assert_no_sorry opposite
assert_no_sorry elevation
assert_no_sorry plane
assert_no_sorry extent
assert_no_sorry crossing
assert_no_sorry onset
assert_no_sorry average
assert_no_sorry signed
end ReciprocalSeamV4.SkyBearing
