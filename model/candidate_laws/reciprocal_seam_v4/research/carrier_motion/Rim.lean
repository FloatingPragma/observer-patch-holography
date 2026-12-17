import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.Rim

/-- An arbitrary polynomial of total degree at most two in three
Cartesian direction cosines, evaluated in an orthonormal frame. -/
def response (a b c d e f g h i j x y z : ℝ) : ℝ :=
  a + b*x + c*y + d*z + e*x^2 + f*y^2 + g*z^2 + h*x*y + i*x*z + j*y*z

theorem mean (a b c d e f g h i j s : ℝ) (scale : 3*s^2=1) :
    let R := response a b c d e f g h i j
    (R s s s + R s (-s) (-s) + R (-s) s (-s) + R (-s) (-s) s)/4 =
      a + (e+f+g)/3 := by
  dsimp [response]
  linear_combination (e+f+g)/3 * scale

/-- The cubic xyz is constant on the four vertices and reverses
sign at their antipodes. -/
theorem cubic (s : ℝ) :
    (s*s*s + s*(-s)*(-s) + (-s)*s*(-s) + (-s)*(-s)*s)/4 = s^3 ∧
    ((-s)*(-s)*(-s) + (-s)*s*s + s*(-s)*s + s*s*(-s))/4 = -s^3 := by
  constructor <;> ring

/-- Squared cross-radius distances are separated by 16 r²/3. -/
theorem matchGap (r err : ℝ) (small : 3*err < 8*r^2) :
    r^2 + err < (r^2 + (2*r)^2 - 2*r*(2*r)*(-1/3)) - err := by
  linarith

assert_no_sorry mean
assert_no_sorry cubic
assert_no_sorry matchGap
end ReciprocalSeamV4.Rim
