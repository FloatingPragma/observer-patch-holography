import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.CatalogueLink.Survey
set_option autoImplicit false

/-- A charge-minus-one exchange on the neighbouring contact prices exactly
    the stationary work contrast in these units. -/
theorem work (v z : ℝ) (h : 5*z=1-v) :
    ((v+3)^2-v^2)/72 = -(45/2)*((2*z-1)/108) := by
  linarith

theorem inverse (a b c d l h : ℝ) :
    let x := a*l+b*h
    let y := c*l+d*h
    (d*x-b*y=(a*d-b*c)*l) ∧ (a*y-c*x=(a*d-b*c)*h) := by
  dsimp
  constructor <;> ring

theorem determinant (c s : ℝ) :
    (c-1)*(-2*c*s) - (2*c^2-2)*s = 2*s*(1-c)*(2*c+1) := by
  ring

/-- Tangent and transverse numerators in the measured slot display. -/
theorem taps :
    ((5*20+(-19)*(-19)+14*(-1) : ℝ)/(5^2+19^2+14^2)=149/194) ∧
    ((5*(-19)-(-19)*20 : ℝ)/(5^2+19^2+14^2)=95/194) := by
  constructor <;> norm_num

assert_no_sorry work
assert_no_sorry inverse
assert_no_sorry determinant
assert_no_sorry taps
end ReciprocalSeam.CatalogueLink.Survey

namespace ReciprocalSeam.CatalogueLink.Survey

theorem matched (l m h q c s : ℝ) (balance : l+m+h=0) :
    (l*c+m+h*c=(l+h)*(c-1)) ∧
    (q*(l*s-h*s)=s*(l*q+m*0+h*(-q))) := by
  constructor
  · linarith
  · ring

assert_no_sorry matched
end ReciprocalSeam.CatalogueLink.Survey
