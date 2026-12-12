import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Scalar steps for a two-charge aperture on an isolated tree. -/

namespace ReciprocalSeam.OW23.ReleasedRadius

open Real

/-- Compare the electric price of a second transfer on one bridge. -/
theorem two_visits (e a b : ℝ) :
    ((e + a + b)^2 - (e + a)^2) - ((e + b)^2 - e^2) = 2*a*b := by ring

theorem spread (d : ℝ) : ((0:ℝ)^2 + d^2 + d^2 + 0^2) / 8 = (d/2)^2 := by ring

/-- Mean of two unit fringes after rotating the first to zero. -/
theorem retained (x : ℝ) :
    ((1+cos (2*x))/2)^2 + (sin (2*x)/2)^2 = cos x ^ 2 := by
  have h := sin_sq_add_cos_sq (2*x)
  rw [cos_two_mul] at h ⊢
  nlinarith

theorem complementary (x : ℝ) :
    ((1+cos x)/2)^2 + (sin x/2)^2 + (((1-cos x)/2)^2 + (sin x/2)^2) = 1 := by
  nlinarith [sin_sq_add_cos_sq x]

/-- Lengths of the transverse Bloch vectors and absolute longitudinal
readings of two separate systems. Mixtures inherit the bound by convexity. -/
theorem separated (a b c d : ℝ)
    (first : a^2+b^2 ≤ 1) (second : c^2+d^2 ≤ 1) :
    a*d + b*c ≤ 1 := by
  nlinarith [sq_nonneg (a-d),sq_nonneg (b-c)]

end ReciprocalSeam.OW23.ReleasedRadius
