import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.AxisClock

/-- The common unmeasured transfer cancels independently in the sharp
and signed comparisons. -/
theorem cancel (p d a : ℝ) (ha : a ≠ 0) :
    let low := a*(1-d)/2
    let high := a*(1+d)/2
    a*p/(low+high)=p ∧ (high-low)/(low+high)=d := by
  dsimp
  rw [show a*(1-d)/2+a*(1+d)/2 = a by ring]
  constructor
  · field_simp
  · field_simp
    ring

/-- On the first unequal pair the two coherent preparations differ
only in the quadrature against the surviving real amplitude. -/
theorem contrast (c s u : ℝ) (unit : c^2+s^2+u^2=1) :
    ((c+s)^2+u^2)/2 = (1+2*c*s)/2 ∧
    ((c-s)^2+u^2)/2 = (1-2*c*s)/2 := by
  constructor <;> linarith

theorem detuning (c s u : ℝ) (hs : s ≠ 0) (unit : c^2+s^2+u^2=1) :
    1-s^2-(2*c*s)^2/(4*s^2)=u^2 := by
  field_simp
  linarith

/-- The root can be enclosed by one corrected centre given bounds on
the inverse score row and the unmodelled remainder. -/
theorem refine (truth proposed residual gain rad : ℝ)
    (h : truth-proposed=gain*residual)
    (e : |residual| ≤ rad) :
    |truth-proposed| ≤ |gain| * rad := by
  rw [h, abs_mul]
  exact mul_le_mul_of_nonneg_left e (abs_nonneg gain)

/-- The shift of the private origins cancels on any common interval. -/
theorem elapsed (a b d x y : ℝ) :
    ((y+b*d)-(y+a*d)) = ((x+b*d)-(x+a*d)) ∧
    ((y+b*d)-(y+a*d))=(b-a)*d := by
  constructor <;> ring

theorem velocity (x y n d : ℝ) :
    ((y-x)/n)/d=(y-x)/(n*d) := by simp only [div_eq_mul_inv, mul_inv_rev]; ring

assert_no_sorry cancel
assert_no_sorry contrast
assert_no_sorry detuning
assert_no_sorry refine
assert_no_sorry elapsed
assert_no_sorry velocity

end ReciprocalSeamV4.AxisClock
