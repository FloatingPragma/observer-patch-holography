import Mathlib.Tactic

namespace OPH.MamenasVisser.MatchedWord

/-- Applying the inverse ratio to each measured material word gives the
same ordinary mass on both held source settings, up to the supplied
common acceptance factor. -/
theorem match_word (p a x c : ℝ) (h : 1 + a*x ≠ 0) :
    (p*(1+a*x))*(c/(1+a*x)) = p*c := by
  field_simp

/-- Equal word weights imply equal expectations for every common readout,
including an independently calibrated conditional range kernel. -/
theorem common_reading {Word : Type*} [Fintype Word]
    (p q reading : Word → ℝ) (same : ∀ w, p w = q w) :
    (∑ w, p w * reading w) = ∑ w, q w * reading w := by
  apply Finset.sum_congr rfl
  intro w _
  rw [same w]

/-- A nonzero measured controller work difference on a fixed word law
precludes a joint-store model in which every mean work is a function of
that law alone. -/
theorem work_requires_other_record {Word : Type*} (f : (Word → ℝ) → ℝ)
    (p q : Word → ℝ) (wplus wminus : ℝ) (same : p = q)
    (right : wplus = f p) (left : wminus = f q) : wplus = wminus := by
  simpa [same, left] using right

/-- With equal recorded volumes, a finite common pressure coefficient
cannot explain a resolved net work difference. -/
theorem equal_volume_work (dp v₁ v₂ w₁ w₂ : ℝ) (volume : v₁ = v₂)
    (pressure : w₁ - w₂ = -dp*(v₁-v₂)) : w₁ = w₂ := by
  rw [volume, sub_self, mul_zero, sub_eq_zero] at pressure
  exact pressure

end OPH.MamenasVisser.MatchedWord
