import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace OPH.MamenasVisser.OpticalWork

/-- A terminal product of independently normalized two-rail readers has
Bell success at most one half. The amplitudes may be complex. -/
theorem product_bell_bound (a b c d : ℂ)
    (source : ‖a‖ ^ 2 + ‖b‖ ^ 2 ≤ 1)
    (pickup : ‖c‖ ^ 2 + ‖d‖ ^ 2 ≤ 1) :
    ‖a * c + b * d‖ ^ 2 / 2 ≤ 1 / 2 := by
  have hsum : ‖a * c + b * d‖ ≤ ‖a‖ * ‖c‖ + ‖b‖ * ‖d‖ := by
    simpa only [norm_mul] using norm_add_le (a * c) (b * d)
  have hbound : (‖a‖ * ‖c‖ + ‖b‖ * ‖d‖) ^ 2 ≤ 1 := by
    have hm := mul_le_mul source pickup (by positivity : 0 ≤ ‖c‖ ^ 2 + ‖d‖ ^ 2)
      (by norm_num : (0 : ℝ) ≤ 1)
    nlinarith [sq_nonneg (‖a‖ * ‖d‖ - ‖b‖ * ‖c‖)]
  have hs := (sq_le_sq₀ (norm_nonneg _) (by positivity)).2 hsum
  linarith

/-- Retaining a public word, forgetting it, or conditioning on any
collection of its branches preserves the same per-arrival bound. This
only uses the product-branch premise and the probabilities of the branches. -/
theorem transcript_bell_bound {ι : Type*} (words : Finset ι)
    (weight read : ι → ℝ) (hw : ∀ w ∈ words, 0 ≤ weight w)
    (hr : ∀ w ∈ words, read w ≤ 1 / 2) :
    ∑ w ∈ words, weight w * read w ≤ (∑ w ∈ words, weight w) / 2 := by
  calc
    _ ≤ ∑ w ∈ words, weight w * (1 / 2) :=
      Finset.sum_le_sum fun w h ↦ mul_le_mul_of_nonneg_left (hr w h) (hw w h)
    _ = _ := by rw [← Finset.sum_mul]; ring

/-- Ordinary local turn meters preserve both local material-plus-store
sums. Their loss and gain after subtracting local work vanish separately. -/
theorem local_work_cancels (di df ri rf sd sf tr tf : ℝ)
    (source : di + sd = df + sf) (pickup : ri + tr = rf + tf) :
    di - df + (sd - sf) = 0 ∧ rf - ri - (tr - tf) = 0 := by
  constructor <;> linarith

end OPH.MamenasVisser.OpticalWork
