import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.Visit

/-- The imbalance between the two electronic histories is the one-count
direction. For x = s - Re L, the phase bound follows by Cauchy. -/
theorem phase (s x y : ℝ) (h : (s-x)^2+y^2 ≤ s^2) :
    y^2/2 ≤ x*(s-x/2) := by nlinarith

/-- The outside and multiple events can overlap. -/
theorem detector (outside multi both good : ℝ)
    (hm : multi ≤ 2*both) (hg : 1-good ≤ multi+outside) :
    1-2*both-outside ≤ good := by linarith

/-- Triangle bound at the two terminal vertices, for an edge carrying
flow x on a unit injection. -/
theorem resistance (x : ℝ) : 1/2 ≤ x^2+(1-x)^2 := by
  nlinarith [sq_nonneg (2*x-1)]

theorem moment (x : ℝ) (h : 0 ≤ x)
    (h2 : x^2 ≤ (7^2/12) * (1/2) * (12/5) / 36^2) :
    x ≤ 615/10000 := by nlinarith

theorem floor (x : ℝ) (h : x ≤ 615/10000) :
    (94:ℝ)/100 < 1-x+x^2/2-x^3/6 := by
  have q : 0 ≤ (615/10000 - x) * (1-(615/10000+x)/2+
      ((615/10000)^2+615/10000*x+x^2)/6) :=
    mul_nonneg (by linarith) (by nlinarith [sq_nonneg x])
  linarith

assert_no_sorry phase
assert_no_sorry detector
assert_no_sorry resistance
assert_no_sorry moment
assert_no_sorry floor
end ReciprocalSeam.OW04.Visit
