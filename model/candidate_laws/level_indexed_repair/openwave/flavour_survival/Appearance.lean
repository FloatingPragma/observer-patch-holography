import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! # Appearance predictions from two disappearance channels

For a closed three-flavour unitary experiment the probability matrix has each
row and each column summing to one. Two such rows and the complementary column
below fix an unmeasured average even when the transitions are directional.
The triangle identity checks whether two fitted weight rows can be orthogonal
and fixes the magnitude of the odd interference coefficient.
-/

namespace OPH.FlavourAppearance

theorem reciprocal_sum (ee em et me mm mt tt : ℝ)
    (from_e : ee + em + et = 1) (from_m : me + mm + mt = 1)
    (into_t : et + mt + tt = 1) : em + me = 1 - ee - mm + tt := by
  linear_combination from_e + from_m - into_t

/-- Write z₁ = x + iy, z₂ = u + iv and z₃ = −z₁ − z₂.
Then Im(z₁ conj z₂) = yu − xv and ℓᵢ = |zᵢ|². -/
theorem triangle_discriminant (x y u v : ℝ) :
    4 * (y*u-x*v)^2 =
    4*(x^2+y^2)*(u^2+v^2) -
      (((x+u)^2+(y+v)^2) - (x^2+y^2) - (u^2+v^2))^2 := by ring

/-- Orthogonality forces one signed area for all three imaginary cross terms. -/
theorem oriented_areas (x y u v : ℝ) :
    v*(-x-u)-u*(-y-v) = y*u-x*v ∧
    y*(-x-u)-x*(-y-v) = -(y*u-x*v) := by constructor <;> ring

end OPH.FlavourAppearance
