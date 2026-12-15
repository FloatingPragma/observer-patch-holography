import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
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

/-- The clock and gated-count integrands after blank calibration.
Here l is the extra wait divided by the blank local interval.
e is the radial echo weight and p the new weight. -/
theorem timing (n m C l e p : ℝ) (wait : l * C = 10) (scale : p * (1+l) = e) :
    e * (C*m-n) + (e+p)*n = p*(n+(C+10)*m) ∧
    n+(1+l)*(C*m) = n+(C+10)*m := by
  rw [← scale]
  constructor
  · linear_combination p*m*wait
  · linear_combination m*wait

/-- dm is the spatial derivative, y=(D-m)/r. The two signs are
the rest and speed-3/5 small-ball limits with positive factors removed. -/
theorem growth (dm y C : ℝ) (pos : 0 < C) (cap : C ≤ 64/15)
    (rest : 0 ≤ dm) (tilt : 0 ≤ 25*dm+9*y) :
    (326/135)*dm ≤ C*(dm+y)+10*dm := by
  have h := mul_nonneg pos.le tilt
  have k := mul_nonneg (sub_nonneg.mpr cap) rest
  linarith only [h, k]

/-- The middle observer normalizes n(w)=0. R is the measured
combination n+(C+10)m. The echo or count identification and the
radial first variation are premises. No endpoint lapse is prescribed. -/
theorem middle_clock {m dm y C D R W : ℝ → ℝ}
    (uw : u < w) (wv : w < v)
    (domain : ∀ x ∈ Icc u v, 0 < C x ∧ C x ≤ 64/15)
    (mr : ∀ x ∈ Icc u v, HasDerivAt m (dm x) x)
    (release : ∀ x ∈ Icc u v, D x = m x + x*y x)
    (sign : ∀ x ∈ Icc u v, 0 ≤ dm x ∧ 0 ≤ 25*dm x + 9*y x)
    (rr : ∀ x ∈ Icc u v, HasDerivAt R
      (C x*(dm x+y x)+10*dm x) x)
    (middle : R w = (C w+10)*m w)
    (weight : ∀ x ∈ Icc u v, 0 < W x)
    (rate : ∀ x ∈ Icc u v, HasDerivAt F
      (W x*(R x-(C w+10)*T)) x)
    (inner : F u ≤ F w) (outer : F v ≤ F w) :
    ∀ x ∈ Icc u v, m x = T ∧ D x = T ∧ R x = (C w+10)*T := by
  have step := fun x (hx : x ∈ Icc u v) =>
    growth (dm x) (y x) (C x) (domain x hx).1 (domain x hx).2
      (sign x hx).1 (sign x hx).2
  have mono := increasing rr fun x hx =>
    le_trans (mul_nonneg (by norm_num : (0:ℝ) ≤ 326/135) (sign x hx).1) (step x hx)
  have fixed := two_means uw wv mono weight rate inner outer
  have zero := flat (uw.trans wv) rr fixed
  have still : ∀ x ∈ Icc u v, 0 ≤ dm x ∧ dm x ≤ 0 := by
    intro x hx
    exact ⟨(sign x hx).1, by linarith only [step x hx, zero x hx]⟩
  have up := increasing mr fun x hx => (still x hx).1
  have down := increasing (fun x hx => (mr x hx).neg) fun x hx =>
    neg_nonneg.mpr (still x hx).2
  have hw : w ∈ Icc u v := ⟨uw.le,wv.le⟩
  have gain : 0 < C w + 10 := by linarith only [(domain w hw).1]
  have level := mul_left_cancel₀ gain.ne' (middle.symm.trans (fixed w hw))
  intro x hx
  have mx : m x = m w := by
    rcases le_total x w with h | h
    · exact le_antisymm (up hx hw h) (neg_le_neg_iff.mp (down hx hw h))
    · exact le_antisymm (neg_le_neg_iff.mp (down hw hx h)) (up hw hx h)
  have h := zero x hx
  have md := le_antisymm (still x hx).2 (still x hx).1
  rw [md, zero_add, mul_zero, add_zero] at h
  have yz := (mul_eq_zero.mp h).resolve_left (domain x hx).1.ne'
  exact ⟨mx.trans level, by rw [release x hx, yz, mul_zero, add_zero, mx, level], fixed x hx⟩

assert_no_sorry timing
assert_no_sorry growth
assert_no_sorry middle_clock

assert_no_sorry flat
assert_no_sorry increasing
assert_no_sorry opposed
assert_no_sorry two_means
assert_no_sorry recover

end ReciprocalSeam.ThreeRims
