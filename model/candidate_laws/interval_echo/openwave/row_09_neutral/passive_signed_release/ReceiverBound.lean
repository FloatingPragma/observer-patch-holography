import Mathlib.Analysis.Normed.Operator.Basic
import Mathlib.Tactic

namespace PassiveSignedRelease

variable {E F : Type*}
variable [NormedAddCommGroup E] [NormedAddCommGroup F]

/-- A detector's recorded light-window vector differs from the prior light
component by the false-frequency response and the perturbed opening. -/
theorem openingAmplitude [NormedSpace ℂ E] [NormedSpace ℂ F]
    (light bright : E →L[ℂ] F) (opening : E →L[ℂ] E) (x : E) (loss : ℝ)
    (contraction : ‖opening x‖ ≤ ‖x‖)
    (perturbation : ‖opening x - x‖ ≤ loss * ‖x‖) :
    ‖(light + bright) (opening x) - light x‖ ≤
      (‖bright‖ + ‖light‖ * loss) * ‖x‖ := by
  have hb : ‖bright (opening x)‖ ≤ ‖bright‖ * ‖x‖ :=
    (bright.le_opNorm _).trans (mul_le_mul_of_nonneg_left contraction (norm_nonneg _))
  have hl : ‖light (opening x - x)‖ ≤ ‖light‖ * (loss * ‖x‖) :=
    (light.le_opNorm _).trans (mul_le_mul_of_nonneg_left perturbation (norm_nonneg _))
  calc
    _ = ‖bright (opening x) + light (opening x - x)‖ := by
      congr 1
      simp
      abel
    _ ≤ ‖bright (opening x)‖ + ‖light (opening x - x)‖ := norm_add_le _ _
    _ ≤ _ := by simpa only [add_mul, mul_assoc] using add_le_add hb hl

/-- Convert an amplitude allowance into an interval for the probability of
the same pre-opening light event. -/
theorem probabilityBounds
    (recorded actual : F) (radius : ℝ) (allowance : ‖recorded - actual‖ ≤ radius) :
    (max 0 (‖recorded‖ - radius)) ^ 2 ≤ ‖actual‖ ^ 2 ∧
      ‖actual‖ ^ 2 ≤ (‖recorded‖ + radius) ^ 2 := by
  have ha := (norm_sub_norm_le recorded actual).trans allowance
  have hb : ‖actual‖ - ‖recorded‖ ≤ radius := by
    have h := norm_sub_norm_le actual recorded
    rw [norm_sub_rev] at h
    exact h.trans allowance
  have lo : max 0 (‖recorded‖ - radius) ≤ ‖actual‖ :=
    max_le (norm_nonneg _) (by linarith)
  have hi : ‖actual‖ ≤ ‖recorded‖ + radius := by linarith
  constructor
  · exact pow_le_pow_left₀ (le_max_left _ _) lo _
  · exact pow_le_pow_left₀ (norm_nonneg _) hi _

/-- A source record whose light lower bound exceeds both complete control
upper bounds carries a positive excess over each control. -/
theorem exceedsControls
    (source idle cut low highIdle highCut : ℝ)
    (sourceLower : low ≤ source) (idleUpper : idle ≤ highIdle)
    (cutUpper : cut ≤ highCut) (separation : max highIdle highCut < low) :
    idle < source ∧ cut < source :=
  ⟨(idleUpper.trans (le_max_left _ _)).trans_lt (separation.trans_le sourceLower),
   (cutUpper.trans (le_max_right _ _)).trans_lt (separation.trans_le sourceLower)⟩

/-- A separated diagonal block and an off-block norm bound limit the
non-surplus weight of any cold eigenstate of the continuous opening. -/
theorem coldNonSurplusBound (weight separation offBlock : ℝ)
    (gap : 0 < separation)
    (projectedEigenEquation : separation ^ 2 * weight ≤ offBlock ^ 2 * (1 - weight)) :
    weight ≤ offBlock ^ 2 / (separation ^ 2 + offBlock ^ 2) := by
  have hdenom : 0 < separation ^ 2 + offBlock ^ 2 := by positivity
  apply (le_div_iff₀ hdenom).2
  nlinarith

end PassiveSignedRelease
