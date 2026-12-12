import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar implications for two neighbouring charged-marker observations. -/
namespace ReciprocalSeam.CatalogueLink.Marker
set_option autoImplicit false

theorem starNoise (x y z : ℝ) (h : x+y+z=0) :
    (x-z)^2 - (y-z)^2 = 3*(x^2-y^2) := by
  rw [show z = -(x+y) by linarith]
  ring

theorem nearTwo :
    (1 - (1/5 + 2/5 : ℝ))^2 + 2*(1/5)^2 + (2/5)^2 = 2/5 := by ring

theorem nearThree :
    (1 - (1/4 + 1/4 : ℝ))^2 + 4*(1/4)^2 = 1/2 := by ring

/-- A stationary gradient at the centre plus any zero-sum incident field
    gives the same total price of the three four-unit moves. -/
theorem price (x y z : ℝ) (h : x+y+z = -3) :
    (((x+4)^2-x^2) + ((y+4)^2-y^2) + ((z+4)^2-z^2)) / 36 = 2/3 := by
  linarith

theorem markerRadii (c x y z : ℝ) (h : c+x+y+z = 0) :
    (4*c+3*x+5*y+5*z = z-(x-y)) ∧
    (4*c+5*x+3*y+5*z = z+(x-y)) := by
  constructor <;> linarith

assert_no_sorry starNoise
assert_no_sorry nearTwo
assert_no_sorry nearThree
assert_no_sorry price
assert_no_sorry markerRadii
end ReciprocalSeam.CatalogueLink.Marker
