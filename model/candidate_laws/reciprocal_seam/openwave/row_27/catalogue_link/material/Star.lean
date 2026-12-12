import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Calibration of a two-exposure material aperture from local readings. -/
namespace ReciprocalSeam.CatalogueLink.Star
set_option autoImplicit false

/-- All, copy the positive leaf, copy the negative leaf, copy both. -/
def split (a x y z : ℝ) : ℝ × ℝ :=
  (x + y - 2*z, a - x - y + z)

/-- A common term survives both copies. The single-weight contributions
    survive exactly one and the double-weight contribution neither. -/
theorem separate (a x y b c d : ℝ) :
    split (a + (x+y)*c + b*d) (a+y*c) (a+x*c) a =
      ((x+y)*c, b*d) := by
  unfold split
  apply Prod.ext <;> simp only <;> ring

/-- u,v are signed local leaf calibrations, k,h are centre contrasts.
    c,d and f,g are the respective cosine means of the two preparations. -/
theorem transfer (u v k h c d f g : ℝ) (hk : k ≠ 0) (hh : h ≠ 0) :
    4 * ((u*f + v*g) - (u*c + v*d)) =
    -4 * (u * (k*c-k*f)/k + v * (h*d-h*g)/h) := by
  field_simp
  ring

/-- Reversing the leaf difference multiplier e also adds a real
    multiple of e to the uniform offset w. Their signed area flips. -/
theorem alias_leaf (x y u v k : ℝ) :
    (-x)*(v+k*y) - (-y)*(u+k*x) = -(x*v-y*u) := by ring

/-- A pulse with twice the amplitude at one fourth the rate preserves the
    quadratic work and reduces the harmonic loss by a known square. -/
theorem doubled (prob amplitude c : ℝ) :
    prob/4 * (2*amplitude)^2 = prob*amplitude^2 ∧
    prob*(1-c) - prob/4*(1-(2*c^2-1)) = prob/2*(1-c)^2 := by
  constructor <;> ring

assert_no_sorry separate
assert_no_sorry transfer
assert_no_sorry alias_leaf
assert_no_sorry doubled
end ReciprocalSeam.CatalogueLink.Star
