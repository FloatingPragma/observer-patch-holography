import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.Confined

noncomputable def nextY (x y : ℝ) := y - x/3
noncomputable def nextX (x y : ℝ) := x + 7 * nextY x y/3
noncomputable def norm (x y : ℝ) := x^2 + 7*y^2 - 7*x*y/3

/-- Once the two incidence identities hold, the full update on each seam
is a fixed reading plus a multiple of the same difference. -/
theorem drift (g d x y : ℝ) :
    g + d*x/7 + d*nextY x y/3 = g + d*nextX x y/7 := by
  unfold nextX
  ring

theorem invariant (x y : ℝ) : norm (nextX x y) (nextY x y) = norm x y := by
  unfold norm nextX nextY
  ring

/-- Two successive changes suffice. A constant background cancels. -/
theorem meter (g d x y : ℝ) :
    let a := g + d*x/7
    let b := g + d*nextX x y/7
    let c := g + d*nextX (nextX x y) (nextY x y)/7
    d^2 * norm x y = 81*((b-a)^2 + (c-b)^2) - 99*(b-a)*(c-b) := by
  dsimp [norm, nextX, nextY]
  ring

theorem sharp (a b : ℝ) :
    261 * a^2 - (81*(a^2+b^2) - 99*a*b) =
      81*(a^2-b^2) + 99/2*((a+b)^2+(a^2-b^2)) := by
  ring

assert_no_sorry drift
assert_no_sorry invariant
assert_no_sorry meter
assert_no_sorry sharp
end ReciprocalSeam.OW04.Confined
