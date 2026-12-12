import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Drifts

/-- x = 1+z. The vacuum feature supplied to the regression is 1/x².
The constant includes spatial curvature. -/
theorem linear {v B A R L K x y : ℝ}
    (h : (B - v)^2 = A*x + R*x^2 + L*y + K) :
    v^2 = 2*v*B + A*x + R*x^2 + L*y + (K-B^2) := by
  linarith

/-- An additive offset on every measured velocity drift changes only
the intercept and constant. This holds also on the sixth observation. -/
theorem offset (v B A R L C x y d : ℝ) :
    (v+d)^2 - (2*(v+d)*(B+d) + A*x + R*x^2 + L*y + (C-2*B*d-d^2)) =
      v^2 - (2*v*B + A*x + R*x^2 + L*y + C) := by ring

/-- The response column and the first design column have correlated errors. -/
theorem perturbation (v B e b : ℝ) :
    (v+e)^2 - v^2 - 2*e*(B+b) = 2*(v-B)*e + e^2 - 2*e*b := by ring

/-- Exact denominator check in the absolute intercept bound. -/
theorem intercept {x a b : ℝ} (hx : x ≤ a + b*x) (hb : b < 1) :
    x ≤ a/(1-b) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-b)).mpr
  nlinarith

theorem different_shape {residual change : ℝ}
    (h : residual < -0.53) (he : change ≤ 0.066) :
    residual + change ≠ 0 := by linarith

end ReciprocalSeam.Drifts
