import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two apertures with one unknown interior, positive common
calibration and a vacuum exterior. factor is the common factor π.
Only the finite arithmetic is asserted. -/
namespace ReciprocalSeam.ShellReadout

/-- The two weighted entropy slopes share an interior term d. Only
the difference of their stationarity residuals appears. -/
theorem paired (factor η e i j d x y u v ru rv : ℝ)
    (inner : x = factor*e*i - d) (outer : y = factor*e*j - d)
    (bi : x - η*u = ru) (bo : y - η*v = rv) :
    η*(v-u) = factor*e*(j-i) + ru-rv := by
  linear_combination -inner + outer + bi - bo

/-- Once the same metric supplies its spherical vacuum response,
the source and the shell fix the amplitude. No interior point value. -/
theorem normalize (factor η e i j μ volume : ℝ)
    (p : factor ≠ 0) (h : η ≠ 0) (neq : i ≠ j)
    (balance : η * volume = factor*e*(j-i))
    (survey : volume = 4*factor*μ*(j-i)) :
    μ = e/(4*η) := by
  rw [survey] at balance
  have q : factor*(j-i)*(μ*(4*η)-e) = 0 := by
    linear_combination balance
  have nz : factor*(j-i) ≠ 0 := mul_ne_zero p (sub_ne_zero.mpr (Ne.symm neq))
  rw [eq_div_iff (mul_ne_zero (by norm_num) h)]
  exact sub_eq_zero.mp ((mul_eq_zero.mp q).resolve_left nz)

/-- A common binary survey supplies the same blank conditional gap
for two widths if both the response and probability slopes double. -/
theorem same_gap (p v g : ℝ) (first : v=p*g) :
    2*v=(2*p)*g := by rw [first, mul_assoc]

theorem release (μ r : ℝ) (h : r ≠ 0) :
    μ / r^2 = 4 * (μ / (2*r)^2) := by
  field_simp
  ring

assert_no_sorry paired
assert_no_sorry normalize
assert_no_sorry same_gap
assert_no_sorry release

end ReciprocalSeam.ShellReadout
