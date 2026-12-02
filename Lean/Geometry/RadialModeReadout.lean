import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Three signed radial-mode readings on a Dirichlet interval

A coherent point preparation at fractional position `r` on a specified
interval, in one angular channel, has signed modal coefficients proportional
to `sin (n * π * r)`. The three gains and the common phase reference are
properties of the detector. The first two readings determine the fractional
position measured from the specified endpoint and predict the third reading.
Assigning that endpoint to a native observer and establishing these detector
responses on its records are additional experimental premises. Signed sine
projections of a timestamp impulse obey the same algebra with `r = t / T`.
The fit alone cannot identify which interval the instrument measures.
-/

namespace OPH.RadialModeReadout

noncomputable section

open Real

/-- The three gain-corrected readings arise from one point with unknown brightness. -/
structure PointReadout (r brightness b₁ b₂ b₃ : ℝ) : Prop where
  interior : 0 < r ∧ r < 1
  bright : 0 < brightness
  first : b₁ = brightness * sin (π * r)
  second : b₂ = brightness * sin (2 * (π * r))
  third : b₃ = brightness * sin (3 * (π * r))

/-- Each signed detector reading is normalized by its own measured nonzero gain. -/
theorem of_calibrated_gains {r s g₁ g₂ g₃ y₁ y₂ y₃ : ℝ}
    (hr : 0 < r ∧ r < 1) (hs : 0 < s)
    (h₁ : g₁ ≠ 0) (h₂ : g₂ ≠ 0) (h₃ : g₃ ≠ 0)
    (yfirst : y₁ = g₁ * (s * sin (π * r)))
    (ysecond : y₂ = g₂ * (s * sin (2 * (π * r))))
    (ythird : y₃ = g₃ * (s * sin (3 * (π * r)))) :
    PointReadout r s (y₁ / g₁) (y₂ / g₂) (y₃ / g₃) := by
  refine ⟨hr, hs, (div_eq_iff h₁).2 ?_, (div_eq_iff h₂).2 ?_, (div_eq_iff h₃).2 ?_⟩
  · exact yfirst.trans (mul_comm _ _)
  · exact ysecond.trans (mul_comm _ _)
  · exact ythird.trans (mul_comm _ _)

def fractionalRadius (b₁ b₂ : ℝ) : ℝ := arccos ((b₂ / b₁) / 2) / π

def predictedThird (b₁ b₂ : ℝ) : ℝ := b₂ ^ 2 / b₁ - b₁

variable {r s b₁ b₂ b₃ : ℝ}

private theorem phase_bounds (hr : 0 < r ∧ r < 1) : 0 < π * r ∧ π * r < π :=
  ⟨mul_pos pi_pos hr.1, (mul_lt_mul_of_pos_left hr.2 pi_pos).trans_eq (mul_one π)⟩

theorem PointReadout.first_pos (h : PointReadout r s b₁ b₂ b₃) : 0 < b₁ := by
  have hx := phase_bounds h.interior
  rw [h.first]
  exact mul_pos h.bright (sin_pos_of_pos_of_lt_pi hx.1 hx.2)

theorem PointReadout.second_ratio (h : PointReadout r s b₁ b₂ b₃) :
    b₂ / b₁ = 2 * cos (π * r) := by
  apply (div_eq_iff h.first_pos.ne').2
  rw [h.second, h.first, sin_two_mul]
  ring

/-- The first two signed readings uniquely determine the fractional position. -/
theorem PointReadout.recover_radius (h : PointReadout r s b₁ b₂ b₃) :
    fractionalRadius b₁ b₂ = r := by
  have hx := phase_bounds h.interior
  unfold fractionalRadius
  rw [h.second_ratio, show 2 * cos (π * r) / 2 = cos (π * r) by ring,
      arccos_cos hx.1.le hx.2.le]
  exact (div_eq_iff pi_pos.ne').2 (mul_comm _ _)

/-- Only the first two reported amplitudes enter the range fit; no measured
third amplitude appears in the hypotheses. -/
theorem radius_from_first_two (hr : 0 < r ∧ r < 1) (hs : 0 < s)
    (first : b₁ = s * sin (π * r)) (second : b₂ = s * sin (2 * (π * r))) :
    fractionalRadius b₁ b₂ = r := by
  let h : PointReadout r s b₁ b₂ (s * sin (3 * (π * r))) := ⟨hr, hs, first, second, rfl⟩
  exact h.recover_radius

/-- Refer the same positive point source and angular channel to the opposite
endpoint of the same interval, using the reflected Dirichlet basis. -/
theorem PointReadout.opposite_endpoint (h : PointReadout r s b₁ b₂ b₃) :
    PointReadout (1 - r) s b₁ (-b₂) b₃ := by
  refine ⟨⟨sub_pos.mpr h.interior.2, sub_lt_self 1 h.interior.1⟩, h.bright, ?_, ?_, ?_⟩
  · rw [show π * (1 - r) = π - π * r by ring, sin_pi_sub]
    exact h.first
  · rw [show 2 * (π * (1 - r)) = 2 * π - 2 * (π * r) by ring, sin_two_pi_sub, h.second]
    ring
  · rw [show 3 * (π * (1 - r)) = (π - 3 * (π * r)) + 2 * π by ring,
        sin_add_two_pi, sin_pi_sub]
    exact h.third

/-- In the two endpoint frames the inferred radii add to one interval length. -/
theorem PointReadout.decoded_endpoint_sum (h : PointReadout r s b₁ b₂ b₃) :
    fractionalRadius b₁ b₂ + fractionalRadius b₁ (-b₂) = 1 := by
  rw [h.recover_radius, h.opposite_endpoint.recover_radius]
  ring

theorem PointReadout.third_factor (h : PointReadout r s b₁ b₂ b₃) :
    b₃ = b₁ * ((b₂ / b₁) ^ 2 - 1) := by
  have hsin : sin (π * r) ^ 2 = 1 - cos (π * r) ^ 2 := by
    linarith [sin_sq_add_cos_sq (π * r)]
  rw [h.second_ratio, h.first, h.third, sin_three_mul]
  calc
    s * (3 * sin (π * r) - 4 * sin (π * r) ^ 3) =
        s * sin (π * r) * (3 - 4 * sin (π * r) ^ 2) := by ring
    _ = _ := by rw [hsin]; ring

/-- A third detector can test this prediction without fitting a range or brightness to it. -/
theorem PointReadout.held_third (h : PointReadout r s b₁ b₂ b₃) :
    b₃ = predictedThird b₁ b₂ := by
  rw [h.third_factor, predictedThird]
  field_simp [h.first_pos.ne']

/-- A supplied interval on the gain-corrected amplitude ratio yields a range interval. -/
theorem PointReadout.radius_bounds (h : PointReadout r s b₁ b₂ b₃)
    {lo hi : ℝ} (hlo : lo ≤ b₂ / b₁) (hhi : b₂ / b₁ ≤ hi) :
    arccos (hi / 2) / π ≤ r ∧ r ≤ arccos (lo / 2) / π := by
  rw [← h.recover_radius, fractionalRadius]
  constructor <;> apply div_le_div_of_nonneg_right _ pi_pos.le <;> apply arccos_le_arccos
  · linarith
  · linarith

/-- Propagate bounds on the first amplitude and the squared second amplitude
to the held third. A positive lower bound on the first is needed for division. -/
theorem PointReadout.held_third_bounds (h : PointReadout r s b₁ b₂ b₃)
    {l u lSq uSq : ℝ} (hl : 0 < l) (hl₁ : l ≤ b₁) (hu₁ : b₁ ≤ u)
    (hSq : 0 ≤ lSq) (hl₂ : lSq ≤ b₂ ^ 2) (hu₂ : b₂ ^ 2 ≤ uSq) :
    lSq / u - u ≤ b₃ ∧ b₃ ≤ uSq / l - l := by
  rw [h.held_third, predictedThird]
  constructor
  · apply sub_le_sub _ hu₁
    exact (div_le_div_of_nonneg_left hSq h.first_pos hu₁).trans
      (div_le_div_of_nonneg_right hl₂ h.first_pos.le)
  · apply sub_le_sub _ hl₁
    exact (div_le_div_of_nonneg_right hu₂ h.first_pos.le).trans
      (div_le_div_of_nonneg_left ((sq_nonneg b₂).trans hu₂) hl hl₁)

/-- Two unresolved positive signals add before the three-mode fit. The
excess of the actual third reading is their weighted variance in mode ratio. -/
theorem mixture_excess {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (u v : ℝ) :
    a * (u ^ 2 - 1) + b * (v ^ 2 - 1) - predictedThird (a + b) (a * u + b * v) =
    a * b / (a + b) * (u - v) ^ 2 := by
  unfold predictedThird
  field_simp [(add_pos ha hb).ne']
  ring

/-- A positive two-point mixture with distinct interior positions fails the
single-point held-third identity even when its first two readings are fitted. -/
theorem distinct_points_exceed_prediction {r' s' c₁ c₂ c₃ : ℝ}
    (h : PointReadout r s b₁ b₂ b₃) (k : PointReadout r' s' c₁ c₂ c₃) (hr : r ≠ r') :
    predictedThird (b₁ + c₁) (b₂ + c₂) < b₃ + c₃ := by
  have hq : b₂ / b₁ ≠ c₂ / c₁ := by
    intro eq
    apply hr
    rw [← h.recover_radius, ← k.recover_radius, fractionalRadius, fractionalRadius, eq]
  have hscale : 0 < b₁ * c₁ / (b₁ + c₁) :=
    div_pos (mul_pos h.first_pos k.first_pos) (add_pos h.first_pos k.first_pos)
  have hprod := mul_pos hscale (sq_pos_of_ne_zero (sub_ne_zero.mpr hq))
  rw [← mixture_excess h.first_pos k.first_pos] at hprod
  rw [← h.third_factor, ← k.third_factor,
      mul_div_cancel₀ b₂ h.first_pos.ne', mul_div_cancel₀ c₂ k.first_pos.ne'] at hprod
  linarith

end

end OPH.RadialModeReadout
