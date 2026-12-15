import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two azimuth residuals per band. Strict weight separation, the
calibration on each band and the two monotonicities are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TwoLaunch.lean -/

namespace ReciprocalSeam.TwoLaunch
open Set

/-- A and B multiply the two monotone readings. J and G accumulate
the respective weights, and S accumulates the combined residual. -/
structure Band (a b g : ℝ) (h m : ℝ → ℝ) where
  A : ℝ → ℝ
  B : ℝ → ℝ
  J : ℝ → ℝ
  G : ℝ → ℝ
  S : ℝ → ℝ
  pos : ∀ x ∈ Icc a b, 0 < A x ∧ 0 < B x
  jrate : ∀ x ∈ Icc a b, HasDerivAt J (A x) x
  grate : ∀ x ∈ Icc a b, HasDerivAt G (B x) x
  rate : ∀ x ∈ Icc a b, HasDerivAt S (A x*(h x+g*m x)+B x*m x) x
  calibration : G b-G a = (2-g)*(J b-J a)
  first : MonotoneOn (fun x => h x+g*m x) (Icc a b)
  second : MonotoneOn m (Icc a b)

/-- The combined derivative at either pair of launch settings.
Here c and d denote the local beta/r^3 factors. -/
theorem settings (K p q c d g h m : ℝ) :
    K*(p*(h-c*m))-q*(h-d*m) =
      (K*p-q)*(h+g*m) + (q*(g+d)-K*p*(g+c))*m := by ring

variable {a b u w v g k : ℝ} {h m : ℝ → ℝ}

/-- Orient the comparison outward from the shared rim z by σ = ±1.
The normalized bound at the rim is independent of g. -/
theorem side (P : Band a b g h m) (order : a < b) {σ z : ℝ} (hs : σ ≠ 0)
    (high : ∀ x ∈ Icc a b, 0 ≤ σ*((h x+g*m x)-(h z+g*m z)))
    (low : ∀ x ∈ Icc a b, 0 ≤ σ*(m x-m z))
    (reading : σ*(P.S b-P.S a) ≤ 0) :
    σ*(h z+2*m z) ≤ 0 ∧
    (h z+2*m z = 0 → ∀ x ∈ Icc a b, h x = h z ∧ m x = m z) := by
  let F := fun x => σ*(P.S x-P.J x*(h z+g*m z)-P.G x*m z)
  let t := fun x => σ*((h x+g*m x)-(h z+g*m z))
  let y := fun x => σ*(m x-m z)
  let f := fun x => P.A x*t x + P.B x*y x
  have rate : ∀ x ∈ Icc a b, HasDerivAt F (f x) x := by
    intro x hx
    dsimp [F, f, t, y]
    convert (((P.rate x hx).sub ((P.jrate x hx).mul_const (h z+g*m z))).sub
      ((P.grate x hx).mul_const (m z))).const_mul σ using 1
    ring
  have mono : MonotoneOn F (Icc a b) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc a b)
      (HasDerivAt.continuousOn rate) (f' := f)
      (fun x hx => (rate x (interior_subset hx)).hasDerivWithinAt) ?_
    intro x hx
    have hx' := interior_subset hx
    exact add_nonneg (mul_nonneg (P.pos x hx').1.le (high x hx'))
      (mul_nonneg (P.pos x hx').2.le (low x hx'))
  have ha := left_mem_Icc.mpr order.le
  have hb := right_mem_Icc.mpr order.le
  have inc := mono ha hb order.le
  have step : F b-F a = σ*(P.S b-P.S a)-(P.J b-P.J a)*(σ*(h z+2*m z)) := by
    dsimp [F]
    linear_combination -σ*m z*P.calibration
  have positive : 0 < P.J b-P.J a := by
    obtain ⟨x, hx, e⟩ := exists_hasDerivAt_eq_slope P.J P.A order
      (HasDerivAt.continuousOn P.jrate) (fun x hx => P.jrate x (mem_Icc_of_Ioo hx))
    rw [← (eq_div_iff (sub_pos.mpr order).ne').mp e]
    exact mul_pos (P.pos x (mem_Icc_of_Ioo hx)).1 (sub_pos.mpr order)
  constructor
  · apply nonpos_of_mul_nonpos_right _ positive
    linarith only [step, inc, reading]
  · intro eq x hx
    rw [eq, mul_zero, mul_zero, sub_zero] at step
    have fixed : ∀ r ∈ Icc a b, F r = F a := by
      intro r hr
      exact le_antisymm ((mono hr hb hr.2).trans (by linarith only [reading, step]))
        (mono ha hr hr.1)
    have dz := (hasDerivWithinAt_const x (Icc a b) (F a)).congr_of_mem fixed hx
    have zero := UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc order x hx)
      (rate x hx).hasDerivWithinAt dz
    change P.A x*t x + P.B x*y x = 0 at zero
    have ht : t x ≤ 0 := by
      apply nonpos_of_mul_nonpos_right _ (P.pos x hx).1
      exact (le_add_of_nonneg_right (mul_nonneg (P.pos x hx).2.le (low x hx))).trans_eq zero
    have ty := le_antisymm ht (high x hx)
    rw [ty, mul_zero, zero_add] at zero
    have xy := (mul_eq_zero.mp zero).resolve_left (P.pos x hx).2.ne'
    have me := sub_eq_zero.mp ((mul_eq_zero.mp xy).resolve_left hs)
    have he := sub_eq_zero.mp ((mul_eq_zero.mp ty).resolve_left hs)
    rw [me] at he
    exact ⟨add_right_cancel he, me⟩

/-- No middle clock comparison is required. An inner lower bound and
outer upper bound on the combined azimuth readings suffice. -/
theorem recover (inner : Band u w g h m) (outer : Band w v k h m)
    (uw : u < w) (wv : w < v)
    (innerRead : inner.S u ≤ inner.S w) (outerRead : outer.S v ≤ outer.S w)
    {C : ℝ} (hc : 0 < C) (anchor : h u = C*m u) :
    ∀ x ∈ Icc u v, h x = 0 ∧ m x = 0 := by
  have l := side inner uw (z := w) (σ := -1) (by norm_num)
    (fun x hx => by
      rw [neg_one_mul, neg_nonneg, sub_nonpos]
      exact inner.first hx (right_mem_Icc.mpr uw.le) hx.2)
    (fun x hx => by
      rw [neg_one_mul, neg_nonneg, sub_nonpos]
      exact inner.second hx (right_mem_Icc.mpr uw.le) hx.2)
    (by linarith only [innerRead])
  have r := side outer wv (z := w) (σ := 1) one_ne_zero
    (fun x hx => by
      rw [one_mul, sub_nonneg]
      exact outer.first (left_mem_Icc.mpr wv.le) hx hx.1)
    (fun x hx => by
      rw [one_mul, sub_nonneg]
      exact outer.second (left_mem_Icc.mpr wv.le) hx hx.1)
    (by linarith only [outerRead])
  have zero : h w+2*m w = 0 := by linarith only [l.1, r.1]
  obtain ⟨hu, mu⟩ := l.2 zero u (left_mem_Icc.mpr uw.le)
  rw [hu, mu] at anchor
  have mz : m w = 0 := by
    have eq : (C+2)*m w = 0 := by linarith only [anchor, zero]
    exact (mul_eq_zero.mp eq).resolve_left (by linarith)
  have hz : h w = 0 := by simpa [mz] using zero
  intro x hx
  suffices h x = h w ∧ m x = m w by simpa only [hz, mz] using this
  rcases le_total x w with le | ge
  · exact l.2 zero x ⟨hx.1, le⟩
  · exact r.2 zero x ⟨ge, hx.2⟩

assert_no_sorry settings
assert_no_sorry side
assert_no_sorry recover

end ReciprocalSeam.TwoLaunch
