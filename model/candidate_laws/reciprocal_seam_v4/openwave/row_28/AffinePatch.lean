import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Pointwise scalar algebra in four dimensions. The flat metric has
signature (-+++), g = η/A² and the flat contraction of dA with itself
is -D. We take the differential formulas as inputs. No differentiability,
field equation, metric identification or physical calibration is inferred. -/

namespace ReciprocalSeam.AffinePatch

noncomputable section

/-- The flat product rule for □(f/A) after inserting F = □f,
G = ∂A · ∂f and H = □A, all flat contractions. -/
def flatQuotient (A f F G H D : ℝ) : ℝ :=
  F / A - 2 * G / A^2 - f * H / A^2 + 2 * f * (-D) / A^3

/-- The supplied scalar wave operator of g in four dimensions. -/
def metricBox (A F G : ℝ) : ℝ := A^2 * F - 2 * A * G

/-- Ricci evaluated on a pair of vectors, with h and e the corresponding
values of the flat Hessian of A and of η. -/
def ricci (A H D h e : ℝ) : ℝ :=
  2 * h / A + e * (H / A + 3 * D / A^2)

/-- The g-trace multiplies the flat trace by A². The flat traces of
the Hessian and of η are H and 4 respectively. -/
def scalar (A H D : ℝ) : ℝ := A^2 * ricci A H D H 4

theorem trace_formula {A : ℝ} (pos : 0 < A) (H D : ℝ) :
    scalar A H D = 6 * A * H + 12 * D := by
  unfold scalar ricci
  field_simp
  ring

theorem conjugation {A : ℝ} (pos : 0 < A) (f F G H D : ℝ) :
    A^3 * flatQuotient A f F G H D =
      metricBox A F G - (A * H + 2 * D) * f := by
  unfold flatQuotient metricBox
  field_simp
  ring

theorem one_sixth {A : ℝ} (pos : 0 < A) (f F G H D : ℝ) :
    A^3 * flatQuotient A f F G H D =
      metricBox A F G - scalar A H D * f / 6 := by
  rw [conjugation pos, trace_formula pos]
  ring

/-- A single point with nonzero curvature times field suffices to
identify the scalar coefficient within this proposed form. -/
theorem unique_coefficient {A f F G H D c : ℝ} (pos : 0 < A)
    (visible : scalar A H D * f ≠ 0)
    (matching : A^3 * flatQuotient A f F G H D =
      metricBox A F G - c * (scalar A H D * f)) : c = 1 / 6 := by
  rw [one_sixth pos] at matching
  apply mul_right_cancel₀ visible
  linarith only [matching]

/-- For affine A both its Hessian and H vanish. -/
theorem affine_ricci {A : ℝ} (pos : 0 < A) (D e : ℝ) :
    ricci A 0 D 0 e = 3 * D * (e / A^2) := by
  unfold ricci
  field_simp
  ring

theorem affine_trace {A : ℝ} (pos : 0 < A) (D : ℝ) :
    scalar A 0 D = 12 * D := by
  rw [trace_formula pos]
  ring

/-- Null vectors have e = 0 in both conformal metrics. -/
theorem affine_null (A D : ℝ) : ricci A 0 D 0 0 = 0 := by
  simp [ricci]

/-- For the two principal gains the difference can be signed, since
only its square enters D. -/
theorem determinant (a b : ℝ) :
    ((a + b) / 2)^2 - ((b - a) / 2)^2 = a * b := by
  ring

theorem affine_wave {A : ℝ} (pos : 0 < A) (a b f F G : ℝ) :
    A^3 * flatQuotient A f F G 0 (((a + b) / 2)^2 - ((b - a) / 2)^2) =
      metricBox A F G - 2 * a * b * f := by
  rw [determinant, conjugation pos]
  ring

/-- The affine two-point kernel with signed displacement e.
The input q is the flat squared length of the unscaled probe. -/
def sample (a b e q : ℝ) : ℝ := a * (a + e * b) / (e^2 * q)

private theorem sample_sum {e q : ℝ} (step : 0 < e) (time : q < 0) (a b : ℝ) :
    sample a b e q + sample a b (-e) q = 2 * a^2 / (e^2 * q) := by
  unfold sample
  field_simp [time.ne]
  ring

/-- The even comparison gives the metric contraction at the centre
exactly for any positive step with the stated kernel at both ends. -/
theorem finite_metric {a e q : ℝ} (pos : 0 < a) (step : 0 < e) (time : q < 0)
    (b : ℝ) :
    2 / (e^2 * (sample a b e q + sample a b (-e) q)) = q / a^2 := by
  rw [sample_sum step time]
  field_simp

/-- The odd comparison divided by the even one gives the directional
logarithmic derivative of the affine gain, without a limiting step. -/
theorem finite_log_gain {a e q : ℝ} (pos : 0 < a) (step : 0 < e) (time : q < 0)
    (b : ℝ) :
    (sample a b e q - sample a b (-e) q) /
      (e * (sample a b e q + sample a b (-e) q)) = b / a := by
  rw [sample_sum step time]
  unfold sample
  field_simp [time.ne]
  ring

/-- Negative inverse-metric contraction of d log A in a flat
orthonormal frame, with p the spatial magnitude of dA. -/
theorem inverse_log_norm {A : ℝ} (pos : 0 < A) (p₀ p : ℝ) :
    -(A^2 * (-(p₀ / A)^2 + (p / A)^2)) = p₀^2 - p^2 := by
  field_simp
  ring

assert_no_sorry trace_formula
assert_no_sorry conjugation
assert_no_sorry one_sixth
assert_no_sorry unique_coefficient
assert_no_sorry affine_ricci
assert_no_sorry affine_trace
assert_no_sorry affine_null
assert_no_sorry determinant
assert_no_sorry affine_wave
assert_no_sorry finite_metric
assert_no_sorry finite_log_gain
assert_no_sorry inverse_log_norm

end
end ReciprocalSeam.AffinePatch
