import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! One rest sign and a comparison of two radial moments.
P and G are primitives, so their endpoint differences are the two integrals.
The optical identification, continuous radial profile and sign are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ConeSign.lean -/

namespace ReciprocalSeam.ConeSign
open Set

variable {u w v T : ℝ} {m p P G : ℝ → ℝ}

private theorem opposed {g F : ℝ → ℝ} (uv : u < v)
    (rate : ∀ x ∈ Icc u v, HasDerivAt F (g x) x)
    (sign : ∀ x ∈ Icc u v, 0 ≤ g x) (ends : F v ≤ F u) :
    ∀ x ∈ Icc u v, g x = 0 := by
  have mono : MonotoneOn F (Icc u v) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc u v)
      (HasDerivAt.continuousOn rate)
      (f' := g) (fun x hx => (rate x (interior_subset hx)).hasDerivWithinAt)
      (fun x hx => sign x (interior_subset hx))
  have fixed : ∀ x ∈ Icc u v, F x = F u := fun x hx =>
    le_antisymm ((mono hx (right_mem_Icc.mpr uv.le) hx.2).trans ends)
      (mono (left_mem_Icc.mpr uv.le) hx hx.1)
  intro x hx
  have hz : HasDerivWithinAt F 0 (Icc u v) x :=
    (hasDerivWithinAt_const x (Icc u v) (F u)).congr_of_mem fixed hx
  exact UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc uv x hx)
    (rate x hx).hasDerivWithinAt hz

/-- The inner comparison and a whole-band upper bound force equality
everywhere. No sign on a second frame is used. -/
theorem recover (pos : 0 < u) (uw : u < w) (wv : w < v)
    (mono : MonotoneOn m (Icc u v)) (cm : ContinuousOn m (Icc u v))
    (hp : ∀ x ∈ Icc u v, 0 < p x)
    (rate : ∀ x ∈ Icc u v, HasDerivAt P (p x * (m x-T)) x)
    (volume : ∀ x ∈ Icc u v, HasDerivAt G (x^3 * (p x * (m x-T))) x)
    (inner : P u ≤ P w) (shell : G v ≤ G u) :
    ∀ x ∈ Icc u v, m x = T := by
  have uv := uw.trans wv
  have lo : Icc u w ⊆ Icc u v := Icc_subset_Icc_right wv.le
  have hi : Icc w v ⊆ Icc u v := Icc_subset_Icc_left uw.le
  let f := fun x => p x * (m x-T)
  let g := fun x => x^3 * f x
  have mid : T ≤ m w := by
    have left : ∀ x ∈ Icc u w, HasDerivAt P (f x) x := fun x hx => rate x (lo hx)
    obtain ⟨a, ha, ea⟩ := exists_hasDerivAt_eq_slope P f uw
      (HasDerivAt.continuousOn left) (fun x hx => left x (mem_Icc_of_Ioo hx))
    have ia := lo (mem_Icc_of_Ioo ha)
    have high : 0 ≤ f a := by
      rw [ea]
      exact div_nonneg (sub_nonneg.mpr inner) (sub_nonneg.mpr uw.le)
    exact (sub_nonneg.mp (nonneg_of_mul_nonneg_right high (hp a ia))).trans
      (mono ia ⟨uw.le,wv.le⟩ ha.2.le)
  have start : m u ≤ T := by
    obtain ⟨a, ha, ea⟩ := exists_hasDerivAt_eq_slope G g uv
      (HasDerivAt.continuousOn volume) (fun x hx => volume x (mem_Icc_of_Ioo hx))
    have ia := mem_Icc_of_Ioo ha
    have low : g a ≤ 0 := by
      rw [ea]
      exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr shell) (sub_nonneg.mpr uv.le)
    have small : f a ≤ 0 := nonpos_of_mul_nonpos_right low (pow_pos (pos.trans ha.1) 3)
    exact (mono (left_mem_Icc.mpr uv.le) ia ha.1.le).trans
      (sub_nonpos.mp (nonpos_of_mul_nonpos_right small (hp a ia)))
  obtain ⟨c,hc,eq⟩ := intermediate_value_Icc uw.le (cm.mono lo)
    (show T ∈ Icc (m u) (m w) from ⟨start,mid⟩)
  have whole : P u ≤ P v := by
    have right : ∀ x ∈ Icc w v, HasDerivAt P (f x) x := fun x hx => rate x (hi hx)
    have rise : MonotoneOn P (Icc w v) :=
      monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc w v)
        (HasDerivAt.continuousOn right)
        (f' := f) (fun x hx => (right x (interior_subset hx)).hasDerivWithinAt)
        (fun x hx => mul_nonneg (hp x (hi (interior_subset hx))).le (sub_nonneg.mpr
          (mid.trans (mono ⟨uw.le,wv.le⟩ (hi (interior_subset hx)) (interior_subset hx).1))))
    exact inner.trans (rise (left_mem_Icc.mpr wv.le) (right_mem_Icc.mpr wv.le) wv.le)
  have pc := pos.trans_le hc.1
  let z := fun x => (x^3-c^3)*f x
  have diff : ∀ x ∈ Icc u v, HasDerivAt (fun y => G y - c^3*P y) (z x) x := by
    intro x hx
    unfold z f
    rw [sub_mul]
    exact (volume x hx).sub ((rate x hx).const_mul (c^3))
  have strict : ∀ x ∈ Icc u v, m x ≠ T → 0 < z x := by
    intro x hx ne
    rcases lt_or_gt_of_ne ne with l | r
    · have xc : x < c := lt_of_not_ge fun h => l.not_ge (eq ▸ mono (lo hc) hx h)
      exact mul_pos_of_neg_of_neg
        (sub_neg.mpr (pow_lt_pow_left₀ xc (pos.trans_le hx.1).le (by decide)))
        (mul_neg_of_pos_of_neg (hp x hx) (sub_neg.mpr l))
    · have cx : c < x := lt_of_not_ge fun h => r.not_ge (eq ▸ mono hx (lo hc) h)
      exact mul_pos (sub_pos.mpr (pow_lt_pow_left₀ cx pc.le (by decide)))
        (mul_pos (hp x hx) (sub_pos.mpr r))
  have all : ∀ x ∈ Icc u v, 0 ≤ z x := by
    intro x hx
    by_cases h : m x = T
    · simp [z,f,h]
    exact (strict x hx h).le
  have ends : G v-c^3*P v ≤ G u-c^3*P u :=
    sub_le_sub shell (mul_le_mul_of_nonneg_left whole (pow_pos pc 3).le)
  intro x hx
  by_contra h
  exact (strict x hx h).ne' (opposed uv diff all ends x hx)

/-- Even without a shell measurement, the weighted increment is nonnegative. -/
theorem lower (pos : 0 < u) (uw : u < w) (wv : w < v)
    (mono : MonotoneOn m (Icc u v)) (cm : ContinuousOn m (Icc u v))
    (hp : ∀ x ∈ Icc u v, 0 < p x)
    (rate : ∀ x ∈ Icc u v, HasDerivAt P (p x * (m x-T)) x)
    (volume : ∀ x ∈ Icc u v, HasDerivAt G (x^3 * (p x * (m x-T))) x)
    (inner : P u ≤ P w) : G u ≤ G v := by
  by_contra! h
  have fixed := recover pos uw wv mono cm hp rate volume inner h.le
  obtain ⟨a, ha, ea⟩ := exists_hasDerivAt_eq_slope G
    (fun x => x^3 * (p x * (m x-T))) (uw.trans wv)
    (HasDerivAt.continuousOn volume) (fun x hx => volume x (mem_Icc_of_Ioo hx))
  have neg := div_neg_of_neg_of_pos (sub_neg.mpr h) (sub_pos.mpr (uw.trans wv))
  rw [← ea, fixed a (mem_Icc_of_Ioo ha)] at neg
  simp at neg

assert_no_sorry recover
assert_no_sorry lower

end ReciprocalSeam.ConeSign
