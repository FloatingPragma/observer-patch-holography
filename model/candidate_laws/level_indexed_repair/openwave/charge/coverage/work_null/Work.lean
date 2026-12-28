import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.Tactic

/-! A finite reciprocal work comparison. Inputs are source superposition,
    reversible quadratic work and nonnegative self-response on the indicated
    real span. No choice of the dimension or rank of the response is needed. -/

namespace ChargingWork

/-- Coefficients of an affine-plus-quadratic work function restricted
    to two preparation amplitudes. The cross coefficient is reciprocal. -/
noncomputable def work (offset la lb aa ab bb x y : ℝ) : ℝ :=
  offset + la * x + lb * y + (aa * x ^ 2 + 2 * ab * x * y + bb * y ^ 2) / 2

theorem three_readings (offset la lb aa ab bb : ℝ) :
    work offset la lb aa ab bb 2 0 + work offset la lb aa ab bb 0 2 -
      2 * work offset la lb aa ab bb 1 1 = aa - 2 * ab + bb := by
  unfold work
  ring

/-- Apply to D = A−B and any test T. Positivity on tD+T bounds
    the test response. The difference need never be prepared physically. -/
theorem probe_bound {dd dt tt : ℝ}
    (positive : ∀ t : ℝ, 0 ≤ dd * (t * t) + (2 * dt) * t + tt) :
    dt ^ 2 ≤ dd * tt := by
  have h := discrim_le_zero positive
  dsimp [discrim] at h
  nlinarith

theorem null_every_probe {dd dt tt : ℝ}
    (positive : ∀ t : ℝ, 0 ≤ dd * (t * t) + (2 * dt) * t + tt)
    (null : dd = 0) : dt = 0 := by
  have h := probe_bound positive
  rw [null, zero_mul] at h
  nlinarith [sq_nonneg dt]

/-- The residual self-response after calibrating against a nonzero standard. -/
theorem standard_residual {xx xe ee : ℝ} (hee : 0 < ee) :
    xx - 2 * (xe / ee) * xe + (xe / ee) ^ 2 * ee = (xx * ee - xe ^ 2) / ee := by
  field_simp [ne_of_gt hee]
  ring

end ChargingWork
