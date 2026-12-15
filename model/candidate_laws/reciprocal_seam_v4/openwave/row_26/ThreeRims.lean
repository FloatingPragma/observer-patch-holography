import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Three independently surveyed rims on a stationary spherical band.
The calibrated small-ball limits, vanishing mixed term, radial equations
and physical identification of the angular and clock records are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ThreeRims.lean -/

namespace ReciprocalSeam.ThreeRims
open Set

variable {u w v T : ℝ} {F g : ℝ → ℝ}

theorem flat (order : u < v) (rate : ∀ x ∈ Icc u v, HasDerivAt F (g x) x)
    (fixed : ∀ x ∈ Icc u v, F x = T) :
    ∀ x ∈ Icc u v, g x = 0 := by
  intro x hx
  have hz : HasDerivWithinAt F 0 (Icc u v) x :=
    (hasDerivWithinAt_const x (Icc u v) T).congr_of_mem fixed hx
  exact UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc order x hx)
    (rate x hx).hasDerivWithinAt hz

theorem increasing (rate : ∀ x ∈ Icc u v, HasDerivAt F (g x) x)
    (sign : ∀ x ∈ Icc u v, 0 ≤ g x) : MonotoneOn F (Icc u v) :=
  monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc u v)
    (HasDerivAt.continuousOn rate)
    (f' := g) (fun x hx => (rate x (interior_subset hx)).hasDerivWithinAt)
    (fun x hx => sign x (interior_subset hx))

/-- A nonpositive increment suffices for a nonnegative derivative. -/
theorem opposed (order : u < v) (rate : ∀ x ∈ Icc u v, HasDerivAt F (g x) x)
    (sign : ∀ x ∈ Icc u v, 0 ≤ g x) (ends : F v ≤ F u) :
    ∀ x ∈ Icc u v, g x = 0 := by
  have mono := increasing rate sign
  apply flat order rate (T := F u)
  intro x hx
  exact le_antisymm ((mono hx (right_mem_Icc.mpr order.le) hx.2).trans ends)
    (mono (left_mem_Icc.mpr order.le) hx hx.1)

/-- F accumulates a positive weight times m−T. It is enough that the
inner weighted mean is at least T and the outer mean is at most T. -/
theorem two_means {m W : ℝ → ℝ} (uw : u < w) (wv : w < v)
    (mono : MonotoneOn m (Icc u v)) (weight : ∀ x ∈ Icc u v, 0 < W x)
    (rate : ∀ x ∈ Icc u v, HasDerivAt F (W x * (m x-T)) x)
    (inner : F u ≤ F w) (outer : F v ≤ F w) :
    ∀ x ∈ Icc u v, m x = T := by
  have l : Icc u w ⊆ Icc u v := Icc_subset_Icc_right wv.le
  have r : Icc w v ⊆ Icc u v := Icc_subset_Icc_left uw.le
  let h := fun x => W x * (m x-T)
  have hl : ∀ x ∈ Icc u w, HasDerivAt F (h x) x := fun x hx => rate x (l hx)
  have hr : ∀ x ∈ Icc w v, HasDerivAt F (h x) x := fun x hx => rate x (r hx)
  obtain ⟨a, ha, ea⟩ := exists_hasDerivAt_eq_slope F h uw
    (HasDerivAt.continuousOn hl) (fun x hx => hl x (mem_Icc_of_Ioo hx))
  obtain ⟨b, hb, eb⟩ := exists_hasDerivAt_eq_slope F h wv
    (HasDerivAt.continuousOn hr) (fun x hx => hr x (mem_Icc_of_Ioo hx))
  have ha' := l (mem_Icc_of_Ioo ha)
  have hb' := r (mem_Icc_of_Ioo hb)
  have high : T ≤ m a := by
    apply sub_nonneg.mp
    apply nonneg_of_mul_nonneg_right _ (weight a ha')
    change 0 ≤ h a
    rw [ea]
    exact div_nonneg (sub_nonneg.mpr inner) (sub_nonneg.mpr uw.le)
  have low : m b ≤ T := by
    apply sub_nonpos.mp
    apply nonpos_of_mul_nonpos_right _ (weight b hb')
    change h b ≤ 0
    rw [eb]
    exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr outer)
      (sub_nonneg.mpr wv.le)
  intro x hx
  rcases le_total x w with left | right
  · have below : ∀ y ∈ Icc u w, 0 ≤ -h y := fun y hy =>
      neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos (weight y (l hy)).le
        (sub_nonpos.mpr ((mono (l hy) hb' (hy.2.trans hb.1.le)).trans low)))
    have hn : ∀ y ∈ Icc u w, HasDerivAt (-F) (-h y) y := fun y hy => (hl y hy).neg
    have z := opposed uw hn below (neg_le_neg inner) x ⟨hx.1, left⟩
    exact sub_eq_zero.mp ((mul_eq_zero.mp (neg_eq_zero.mp z)).resolve_left (weight x hx).ne')
  · have above : ∀ y ∈ Icc w v, 0 ≤ h y := fun y hy =>
      mul_nonneg (weight y (r hy)).le
        (sub_nonneg.mpr (high.trans (mono ha' (r hy) (ha.2.le.trans hy.1))))
    have z := opposed wv hr above outer x ⟨right, hx.2⟩
    exact sub_eq_zero.mp ((mul_eq_zero.mp z).resolve_left (weight x hx).ne')

/-- bn and bU are the limiting normalized fixed-volume residuals,
with the pressure and radial identities in cleared form. Staticity
removes the mixed radial term. n is the log-lapse response minus the
target response. Only its end difference is compared. -/
theorem recover {m dm W D n dn bn bU : ℝ → ℝ} {η a : ℝ}
    (uw : u < w) (wv : w < v) (gain : 0 < η) (boost : a ≠ 0)
    (domain : ∀ x ∈ Icc u v, 0 < x ∧ 0 < 1-x^2)
    (mr : ∀ x ∈ Icc u v, HasDerivAt m (dm x) x)
    (rest : ∀ x ∈ Icc u v, x^2*bn x = -(2*η*dm x))
    (moving : ∀ x ∈ Icc u v, x^3*bU x =
      -(2*η*((1+a^2)*x*dm x + a^2*(D x-m x))))
    (sign : ∀ x ∈ Icc u v, bn x ≤ 0 ∧ bU x ≤ 0)
    (weight : ∀ x ∈ Icc u v, 0 < W x)
    (rate : ∀ x ∈ Icc u v, HasDerivAt F (W x*(m x-T)) x)
    (inner : F u ≤ F w) (outer : F v ≤ F w)
    (nr : ∀ x ∈ Icc u v, HasDerivAt n (dn x) x)
    (clock : ∀ x ∈ Icc u v, x^2*(1-x^2)^2*dn x =
      (1-x^2)*(D x-T) - 2*x^2*(m x-T))
    (ends : n v ≤ n u) :
    ∀ x ∈ Icc u v, m x = T ∧ D x = T := by
  have rise : ∀ x ∈ Icc u v, 0 ≤ dm x := by
    intro x hx
    have h := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg x) (sign x hx).1
    rw [rest x hx] at h
    exact nonneg_of_mul_nonneg_right (neg_nonpos.mp h) (by positivity : 0 < 2*η)
  have fixed := two_means uw wv (increasing mr rise) weight rate inner outer
  have zero := flat (uw.trans wv) mr fixed
  have step : ∀ x ∈ Icc u v, 0 ≤ dn x := by
    intro x hx
    obtain ⟨p,q⟩ := domain x hx
    have h := mul_nonpos_of_nonneg_of_nonpos (pow_pos p 3).le (sign x hx).2
    rw [moving x hx, zero x hx, fixed x hx, mul_zero, zero_add] at h
    have positive := nonneg_of_mul_nonneg_right (neg_nonpos.mp h) (by positivity : 0 < 2*η)
    have pull := nonneg_of_mul_nonneg_right positive (sq_pos_of_ne_zero boost)
    apply nonneg_of_mul_nonneg_right _ (by positivity : 0 < x^2*(1-x^2)^2)
    rw [clock x hx, fixed x hx, sub_self, mul_zero, sub_zero]
    exact mul_nonneg q.le pull
  have dz := opposed (uw.trans wv) nr step ends
  intro x hx
  have h := clock x hx
  rw [dz x hx, fixed x hx, sub_self, mul_zero, mul_zero, sub_zero] at h
  exact ⟨fixed x hx, sub_eq_zero.mp
    ((mul_eq_zero.mp h.symm).resolve_left (domain x hx).2.ne')⟩

assert_no_sorry flat
assert_no_sorry increasing
assert_no_sorry opposed
assert_no_sorry two_means
assert_no_sorry recover

end ReciprocalSeam.ThreeRims
