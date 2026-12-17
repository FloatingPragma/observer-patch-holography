import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The labelled pilots have Gram off-diagonal -g.
The hypotheses refer only to measured contrasts on the common analyzer. -/
namespace ReciprocalSeamV4.SkyOrient

/-- Projection onto the first labelled pilot. Cycle the three labels. -/
theorem recover (x y z g s : ℝ) (hg : 1+g ≠ 0)
    (conserved : x+y+z=0) (contrast : 3*s=x-g*y-g*z) :
    3*s/(1+g) = x := by
  apply (div_eq_iff hg).mpr
  linear_combination contrast - g*conserved

/-- No component along the sum of the three pilots. -/
theorem transverse (x y z g a b c : ℝ)
    (conserved : x+y+z=0)
    (ha : 3*a=x-g*y-g*z) (hb : 3*b=y-g*z-g*x) (hc : 3*c=z-g*x-g*y) :
    a+b+c=0 := by
  linear_combination (ha + hb + hc + (1-2*g)*conserved) / 3

/-- Subtracting the pilot mean yields a regular planar triple. -/
theorem centered (g s : ℝ) (mean : 3*s=1-2*g) :
    2*(-g-s) = -(1-s) := by
  linear_combination -mean

/-- The two unturned native triples have two opposite pairs. The third
pair has dot -g. The six cross terms for distinct labels are +g. -/
theorem twoNormals (g : ℝ) (square : 5*g^2=1) (gap : 1-2*g ≠ 0) :
    (-2-g+6*g)/(3*(1-2*g)) = 5*g/3 := by
  apply (div_eq_iff (mul_ne_zero (by norm_num) gap)).mpr
  linear_combination 2*square

/-- Consequence at any further marked write when the record map is affine. -/
theorem register (a b c d x y : ℝ)
    (h : a=x+y) (k : b=x+8*y) (l : c=x+d*y) :
    7*(c-a) = (d-1)*(b-a) := by
  linear_combination 7*l - (d-1)*k + (d-8)*h

assert_no_sorry recover
assert_no_sorry transverse
assert_no_sorry centered
assert_no_sorry twoNormals
assert_no_sorry register

end ReciprocalSeamV4.SkyOrient
