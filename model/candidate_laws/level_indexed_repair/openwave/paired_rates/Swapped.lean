import Mathlib.Tactic

namespace PairedRate

/-- Two common-brightness blocks, with the responses exchanged between arms. -/
theorem swapped_ratio (f g a b c d u v : ℝ)
    (hf : 0 < f) (hg : 0 < g) (hb : 0 < b) (hc : 0 < c) (hv : 0 < v) :
    (f*a*u) * (g*d*u) / ((f*b*v) * (g*c*v)) =
      (a*d / (b*c)) * (u/v)^2 := by
  field_simp [hf.ne', hg.ne', hb.ne', hc.ne', hv.ne']

/-- Certified drift in the relative acceptance bounds the squared rate ratio. -/
theorem drift_window (cross drift lo hi ratio : ℝ)
    (hlo : 0 < lo) (hl : lo ≤ drift) (hu : drift ≤ hi)
    (reading : cross = drift * ratio^2) :
    cross / hi ≤ ratio^2 ∧ ratio^2 ≤ cross / lo := by
  constructor
  · apply (div_le_iff₀ (lt_of_lt_of_le hlo (hl.trans hu))).mpr
    nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sq_nonneg ratio)]
  · apply (le_div_iff₀ hlo).mpr
    nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sq_nonneg ratio)]

/-- All three measured mixed contrasts vanish on exactly the equal-weight reader. -/
theorem pilot_invariant (a b g : ℝ) :
    (b-a = 0 ∧ g-b = 0 ∧ a-g = 0) ↔ (a = b ∧ b = g) := by
  constructor
  · rintro ⟨h, k, _⟩
    constructor <;> linarith
  · rintro ⟨rfl, rfl⟩
    simp

end PairedRate
