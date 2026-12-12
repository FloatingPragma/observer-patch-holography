import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.CentralBall

/-- Subtract the first emitter's row from the other three. Equal cosines
to one unit direction force zero determinant of the three differences. -/
theorem circle {a b c d e f g h i x y z : ℝ}
    (r₁ : a*x + b*y + c*z = 0) (r₂ : d*x + e*y + f*z = 0)
    (r₃ : g*x + h*y + i*z = 0) (unit : x^2 + y^2 + z^2 = 1) :
    a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g) = 0 := by
  let D := a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
  have hx : D*x = 0 := by
    dsimp [D]
    linear_combination (e*i-f*h)*r₁ + (c*h-b*i)*r₂ + (b*f-c*e)*r₃
  have hy : D*y = 0 := by
    dsimp [D]
    linear_combination (f*g-d*i)*r₁ + (a*i-c*g)*r₂ + (c*d-a*f)*r₃
  have hz : D*z = 0 := by
    dsimp [D]
    linear_combination (d*h-e*g)*r₁ + (b*g-a*h)*r₂ + (a*e-b*d)*r₃
  change D = 0
  linear_combination x*hx+y*hy+z*hz-D*unit

/-- Along any base curve X = |dr|², v = dr/ds, w = dX/ds and t = □r. -/
theorem conserved {r X v w t Λ : ℝ}
    (angular : 1-X-r*t=Λ*r^2) (base : w=t*v) :
    v*(1-X)-r*w-Λ*r^2*v=0 := by
  linear_combination v*angular-r*base

theorem marginal {R Λ : ℝ} (positive : 0 < R)
    (zeroMass : R*(1-0)-Λ*R^3/3=0) : Λ*R^2=3 := by
  have h : R*(Λ*R^2-3)=0 := by linear_combination -3*zeroMass
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (ne_of_gt positive))

assert_no_sorry circle
assert_no_sorry conserved
assert_no_sorry marginal
end ReciprocalSeam.CentralBall
