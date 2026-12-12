import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparisons of the modular responses in NOTE.md. Charge
normalization and region identification are hypotheses. -/

namespace ReciprocalSeam.Disk
set_option autoImplicit false

/-- s is the entropy slope multiplied by c/π. j can include a nonlocal
flux moment. Both regions have to contain its support. -/
theorem two_radii (a b e j sa sb ea eb : ℝ)
    (ha : a * (sa - ea) = a^2 * e - j)
    (hb : b * (sb - eb) = b^2 * e - j) :
    b*sb - a*sa - (b^2-a^2)*e = b*eb-a*ea := by
  linear_combination hb-ha

/-- Compare one disk at three times. The unknown initial moment and
its unknown first derivative both disappear. -/
theorem three_times (a h c e j k sm s sp em e0 ep : ℝ)
    (left : a * (sm - em) = a^2*e - (j - h*k + c^2*h^2*e))
    (middle : a * (s - e0) = a^2*e - j)
    (right : a * (sp - ep) = a^2*e - (j + h*k + c^2*h^2*e)) :
    a * (2*s-sm-sp) - 2*c^2*h^2*e = a * (2*e0-em-ep) := by
  linear_combination 2*middle-left-right

/-- The moment computed from canonical stress alone misses the
magnetic-flux contribution. u and v are the two quadratic energies. -/
theorem moment (u v e accel flux : ℝ)
    (energy : 2*e=u+v) (stress : accel=2*v) (correction : flux=u-v) :
    accel+flux=2*e := by linarith

/-- Normalized change in the overlap of the two record collections.
g is the loss of shared information times a/(b-a). -/
theorem extension (a b e j sa sb g : ℝ)
    (ha : a*sa=a^2*e-j) (hb : b*sb=b^2*e-j)
    (read : (b-a)*g=a*(sb-sa)) :
    (b-a)*(b*g-a*b*e-j)=0 := by
  linear_combination b*read+a*hb-b*ha

assert_no_sorry two_radii
assert_no_sorry three_times
assert_no_sorry moment
assert_no_sorry extension
end ReciprocalSeam.Disk
