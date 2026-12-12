import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar ingredients of the free-field star comparison. The charge
support, native column, oscillatory estimates and spectra are in NOTE. -/
namespace ReciprocalSeam.StarFlight
set_option autoImplicit false

theorem minimum (x y z : ℝ) (flux : x+y+z = -3) :
    x^2+y^2+z^2 = 3 + (x+1)^2+(y+1)^2+(z+1)^2 := by linarith

theorem prices :
    ((2/3)/108 : ℝ) = 1/162 ∧
    ((16*(2/3)-8)/108 : ℝ) = 2/81 := by norm_num

theorem moment :
    ((16+2)*(1+1/4+1/4) * (4*(1/2)*(1/4)*(1/2)) : ℝ) = 27/4 := by norm_num

theorem terms (c y r d s : ℝ) :
    d/32*(c*(-(2*y)^2/2) + s*r) =
      -(d*c/16)*y^2 + d*s*r/32 := by ring

theorem divergent (w r t : ℝ) (positive : 0 < r)
    (lower : r*t ≤ w) : t ≤ w/r := (le_div_iff₀ positive).2 (by linarith)

assert_no_sorry minimum
assert_no_sorry prices
assert_no_sorry moment
assert_no_sorry terms
assert_no_sorry divergent
end ReciprocalSeam.StarFlight
