import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Ring

namespace SourceProjection

open Set

/-- For a smooth scalar position along a fixed axis, the three positional
readings determine a value of the second derivative attained between them.
The two time intervals may have different positive lengths. -/
theorem exists_projected_acceleration (f : ℝ → ℝ) (A B u v : ℝ)
    (hu : 0 < u) (hv : 0 < v)
    (hf : ContinuousOn f (Icc 0 (u + v)))
    (h₁ : ∀ t ∈ Ioo 0 (u + v), DifferentiableAt ℝ f t)
    (h₂ : ∀ t ∈ Ioo 0 (u + v), DifferentiableAt ℝ (deriv f) t)
    (hstart : f 0 = A) (hmiddle : f u = 0) (hend : f (u + v) = B) :
    ∃ c ∈ Ioo 0 (u + v),
      deriv (deriv f) c = 2 * (A / u + B / v) / (u + v) := by
  let k := (A / u + B / v) / (u + v)
  let g := fun t : ℝ => f t - (t - u) * (k * t - A / u)
  let g₁ := fun t : ℝ => deriv f t - ((k * t - A / u) + (t - u) * k)
  have hgc : ContinuousOn g (Icc 0 (u + v)) :=
    hf.sub (by fun_prop)
  have hg₁ (t : ℝ) (ht : t ∈ Ioo 0 (u + v)) : HasDerivAt g (g₁ t) t := by
    simpa [g, g₁] using (h₁ t ht).hasDerivAt.sub
      (((hasDerivAt_id t).sub_const u).mul (((hasDerivAt_id t).const_mul k).sub_const (A / u)))
  have hg₂ (t : ℝ) (ht : t ∈ Ioo 0 (u + v)) :
      HasDerivAt g₁ (deriv (deriv f) t - (k + k)) t := by
    simpa [g₁] using (h₂ t ht).hasDerivAt.sub
      ((((hasDerivAt_id t).const_mul k).sub_const (A / u)).add
        (((hasDerivAt_id t).sub_const u).mul_const k))

  have g0 : g 0 = 0 := by
    dsimp only [g]
    rw [hstart]
    field_simp [ne_of_gt hu]
    ring
  have gu : g u = 0 := by simp [g, hmiddle]
  have guv : g (u + v) = 0 := by
    have hk : k * (u + v) = A / u + B / v := div_mul_cancel₀ _ (ne_of_gt (add_pos hu hv))
    dsimp only [g]
    rw [hend, hk]
    field_simp [ne_of_gt hu, ne_of_gt hv]
    ring

  have huv : u < u + v := lt_add_of_pos_right u hv
  obtain ⟨l, hl, hgl⟩ := exists_hasDerivAt_eq_zero hu
    (hgc.mono (Icc_subset_Icc_right huv.le)) (g0.trans gu.symm)
    (fun t ht => hg₁ t ⟨ht.1, ht.2.trans huv⟩)
  obtain ⟨r, hr, hgr⟩ := exists_hasDerivAt_eq_zero huv
    (hgc.mono (Icc_subset_Icc_left hu.le)) (gu.trans guv.symm)
    (fun t ht => hg₁ t ⟨hu.trans ht.1, ht.2⟩)
  have inside (t : ℝ) (ht : t ∈ Icc l r) : t ∈ Ioo 0 (u + v) :=
    ⟨hl.1.trans_le ht.1, ht.2.trans_lt hr.2⟩
  obtain ⟨c, hc, hz⟩ := exists_hasDerivAt_eq_zero (hl.2.trans hr.1)
    (fun t ht => (hg₂ t (inside t ht)).continuousAt.continuousWithinAt)
    (hgl.trans hgr.symm) (fun t ht => hg₂ t (inside t ⟨ht.1.le, ht.2.le⟩))
  refine ⟨c, inside c ⟨hc.1.le, hc.2.le⟩, ?_⟩
  calc
    deriv (deriv f) c = k + k := sub_eq_zero.mp hz
    _ = 2 * (A / u + B / v) / (u + v) := by dsimp [k]; ring

end SourceProjection
