import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar algebra for a unit ball. The stress integral, Einstein constraint,
area calibration and any admissible preparation path are hypotheses. -/
namespace Spindle.Diamond

theorem surface (k i t v a : ℝ)
    (constraint : v - a/2 = (k + i - t/3)/4) :
    v - (a - t/6)/2 = (k + i)/4 ∧
    (v - i/4) - (a - t/6)/2 = k/4 := by
  constructor <;> linarith

/-- Deficit at fixed ordinary volume with a scalar surface correction. -/
theorem cost (k i t a scale : ℝ)
    (fixed : 0 - a/2 = (k + i - t/3)/4) :
    -(2*scale)*(a - t/6) = scale*(k + i) := by
  have h : a - t/6 = -(k+i)/2 := by linarith
  rw [h]
  ring

/-- Distinguishability floor, given a common comparison instrument. -/
theorem comparison (d k i measured scale : ℝ)
    (area : d = (k+i)/4)
    (channel : measured ≤ scale*(k+i)) :
    measured ≤ 4*scale*d := by
  rw [area]
  convert channel using 1
  ring

/-- Two equally numerous branch labels at a symmetric entropy maximum. -/
theorem fair_price (derivative gain left right : ℝ)
    (symmetry : derivative = -derivative)
    (positive : 0 < gain)
    (stationary : derivative - gain*(left-right) = 0) :
    left = right := by
  have h : gain * (left-right) = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left positive.ne')

/-- A bounded entropy slope cannot account for an excessive signed price. -/
theorem budget (observed error cost hand bound : ℝ)
    (meter : observed - error ≤ cost)
    (capacity : hand ≤ bound)
    (shortfall : bound < observed - error) :
    hand ≠ cost := by
  intro h
  linarith

/-- An extra bounded register cannot close a gap beyond its joint capacity.
The hand allowance includes at least two bits per contributing encounter. -/
theorem extra_slots (lower cost hands unitCost : ℝ)
    (measurement : lower ≤ cost)
    (pair : 2*unitCost ≤ hands)
    (large : 823*hands < 2*lower) :
    hands + 821*unitCost < cost := by
  linarith

/-- Quadratic cost gap including the displacement of the loop reading. -/
theorem gap (x y dx dy a b c : ℝ) :
    (a*x^2 + 2*b*x*y + c*y^2) -
    (a*(x-dx)^2 + 2*b*(x-dx)*(y-dy) + c*(y-dy)^2) =
    2*(a*dx+b*dy)*(x-dx/2) + 2*(b*dx+c*dy)*(y-dy/2) := by
  ring

assert_no_sorry surface
assert_no_sorry cost
assert_no_sorry comparison
assert_no_sorry fair_price
assert_no_sorry budget
assert_no_sorry extra_slots
assert_no_sorry gap
#print axioms fair_price
#print axioms comparison
#print axioms budget

end Spindle.Diamond
