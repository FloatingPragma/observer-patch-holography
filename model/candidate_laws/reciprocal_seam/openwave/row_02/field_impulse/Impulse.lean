import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra for the signed translation-angle response of a real three-home
preparation. The link from the measured sine quadratures to the derivative is
the Schrödinger and Fourier calculation in the accompanying experiment. -/
namespace ReciprocalSeam.FieldImpulse

/-- A common directional bias is recovered from the two outgoing work readings. -/
theorem directionalWork (base bias : ℝ) :
    ((base + bias) - (base - bias)) / 2 = bias := by ring

/-- The only first-order shift coherences are across one and two links.
The squared alternating sum is the Fourier weight at the cut times 2π. -/
theorem launchImpulse (a b c field : ℝ) (norm : a^2 + b^2 + c^2 = 1) :
    -2 * field * (a*b + b*c - a*c) = -field * (1 - (a - b + c)^2) := by
  calc
    -2 * field * (a*b + b*c - a*c) =
      -field * ((a^2+b^2+c^2) - (a-b+c)^2) := by ring
    _ = _ := by rw [norm]

theorem zeroAtCut (a b c field : ℝ) (norm : a^2 + b^2 + c^2 = 1)
    (node : a - b + c = 0) :
    -2 * field * (a*b + b*c - a*c) = -field := by
  rw [launchImpulse a b c field norm, node]
  ring

/-- The launch amplitudes (-x, 2x, -x) with 6x²=1 reverse the sign. -/
theorem reversedSides (x field : ℝ) (norm : 6 * x^2 = 1) :
    -2 * field * ((-x)*(2*x) + (2*x)*(-x) - (-x)*(-x)) = 5 * field / 3 := by
  calc
    _ = (5 * field / 3) * (6 * x^2) := by ring
    _ = _ := by rw [norm, mul_one]

end ReciprocalSeam.FieldImpulse
