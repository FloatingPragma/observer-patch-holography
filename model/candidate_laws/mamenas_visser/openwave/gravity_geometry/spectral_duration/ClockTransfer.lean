import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Two independently recorded responses to the same positive reference clock. -/
namespace MamenasVisser.SpectralDuration
open Set

theorem stoppedMode (r u z : ℂ) (h : (1 + r) * z = 1 + r * u * z) :
    (1 + r * (1 - u)) * z = 1 := by linear_combination h

noncomputable def phase (a c t : ℝ) : ℝ := Real.arctan (c*t/(1+a*t))
noncomputable def decay (d t : ℝ) : ℝ := Real.log (1+d*t)
noncomputable def den (a t : ℝ) : ℝ := 1+2*a*t+2*a*t^2

private theorem den_pos {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : 0 < den a t := by
  unfold den
  positivity

theorem phaseDerivative {a c t : ℝ} (ha : 0 < a) (ht : 0 ≤ t)
    (hcirc : a^2+c^2=2*a) :
    HasDerivAt (phase a c) (c/den a t) t := by
  have hn : 0 < 1+a*t := by positivity
  have hden := den_pos ha ht
  have hg := ((hasDerivAt_id t).const_mul c).div
    (((hasDerivAt_id t).const_mul a).const_add 1) hn.ne'
  have hh := (Real.hasDerivAt_arctan _).comp t hg
  change HasDerivAt (phase a c) _ t at hh
  convert hh using 1
  dsimp [den, id]
  have hn2 : (1+a*t)^2+(c*t)^2 ≠ 0 := by positivity
  unfold den at hden
  field_simp
  linear_combination c*t^2 * hcirc

theorem decayDerivative {d t : ℝ} (hd : 0 < d) (ht : 0 ≤ t) :
    HasDerivAt (decay d) (d/(1+d*t)) t := by
  have hn : 0 < 1+d*t := by positivity
  have hg := ((hasDerivAt_id t).const_mul d).const_add 1
  have hh := (Real.hasDerivAt_log hn.ne').comp t hg
  change HasDerivAt (decay d) _ t at hh
  convert hh using 1
  simp [div_eq_mul_inv, mul_comm]

theorem derivativeRatioDrops {a c d x y : ℝ} (ha : 0 < a) (hc : 0 < c)
    (hd : 0 < d) (hda : d ≤ a) (hx : 0 ≤ x) (hxy : x < y) :
    (c/den a y)/(d/(1+d*y)) < (c/den a x)/(d/(1+d*x)) := by
  have hy := hx.trans hxy.le
  have hxden := den_pos ha hx
  have hyden := den_pos ha hy
  have hxnum : 0 < 1+d*x := by positivity
  have hynum : 0 < 1+d*y := by positivity
  have h2 : 0 < 2*a-d := by linarith
  have hgap : 0 < y-x := sub_pos.mpr hxy
  have hfactor : 0 < (y-x)*((2*a-d)+2*a*(x+y)+2*a*d*x*y) := by positivity
  have hcross : (1+d*y)*den a x < (1+d*x)*den a y := by
    unfold den
    nlinarith only [hfactor]
  simp only [div_div_eq_mul_div, div_mul_eq_mul_div, div_div] 
  field_simp
  linarith only [hcross, mul_comm (den a y) (1+d*x)]

private theorem slopeBetween (f fp g gp : ℝ → ℝ) {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y)
    (hf : ∀ t, 0 ≤ t → HasDerivAt f (fp t) t)
    (hg : ∀ t, 0 ≤ t → HasDerivAt g (gp t) t) :
    ∃ t ∈ Ioo x y, (g y-g x)*fp t=(f y-f x)*gp t := by
  exact exists_ratio_hasDerivAt_eq_ratio_slope f fp hxy
    (fun t ht => (hf t (hx.trans ht.1)).continuousAt.continuousWithinAt)
    (fun t ht => hf t (hx.trans ht.1.le)) g gp
    (fun t ht => (hg t (hx.trans ht.1)).continuousAt.continuousWithinAt)
    (fun t ht => hg t (hx.trans ht.1.le))

theorem ratioFromOrigin (f fp g gp : ℝ → ℝ) {x y : ℝ} (hx : 0 < x) (hxy : x < y)
    (hf : ∀ t, 0 ≤ t → HasDerivAt f (fp t) t)
    (hg : ∀ t, 0 ≤ t → HasDerivAt g (gp t) t)
    (hzero : f 0=0) (gzero : g 0=0) (hgp : ∀ t, 0 ≤ t → 0 < gp t)
    (gx : 0 < g x) (gxy : g x < g y)
    (hdrop : ∀ i j, 0 ≤ i → i < j → fp j/gp j < fp i/gp i) :
    f y/g y < f x/g x := by
  obtain ⟨i, hi, hi'⟩ := slopeBetween f fp g gp (le_refl 0) hx hf hg
  obtain ⟨j, hj, hj'⟩ := slopeBetween f fp g gp hx.le hxy hf hg
  rw [gzero,hzero,sub_zero,sub_zero] at hi'
  have h1 : f x / g x = fp i / gp i := by
    apply (div_eq_div_iff gx.ne' (hgp i hi.1.le).ne').2
    linarith only [hi', mul_comm (g x) (fp i)]
  have h2 : (f y-f x)/(g y-g x)=fp j/gp j := by
    apply (div_eq_div_iff (sub_pos.mpr gxy).ne' (hgp j (hx.trans hj.1).le).ne').2
    linarith only [hj',mul_comm (g y-g x) (fp j)]
  have hseg := hdrop i j hi.1.le (hi.2.trans hj.1)
  rw [← h1, ← h2] at hseg
  have hprod := (div_lt_div_iff₀ (sub_pos.mpr gxy) gx).1 hseg
  apply (div_lt_div_iff₀ (gx.trans gxy) gx).2
  nlinarith only [hprod]

/-- On a redshifted path the e-fold duration stretches more than the line period. -/
theorem sameEmitterOrder {a c d x y : ℝ} (ha : 0 < a) (hc : 0 < c)
    (hd : 0 < d) (hda : d ≤ a) (hcirc : a^2+c^2=2*a)
    (hx : 0 < x) (hxy : x < y) :
    1 < (decay d y / decay d x) * (phase a c x / phase a c y) := by
  have gx : 0 < decay d x := Real.log_pos (by nlinarith only [mul_pos hd hx])
  have gyx : decay d x < decay d y := by
    apply Real.log_lt_log (by positivity : 0 < 1+d*x)
    linarith only [mul_lt_mul_of_pos_left hxy hd]
  have fy : 0 < phase a c y := by
    apply Real.arctan_pos.mpr
    have hy := hx.trans hxy
    positivity
  have hh := ratioFromOrigin (phase a c) (fun t => c/den a t) (decay d)
    (fun t => d/(1+d*t)) hx hxy (fun _ ht => phaseDerivative ha ht hcirc)
    (fun _ ht => decayDerivative hd ht) (by simp [phase]) (by simp [decay])
    (fun t ht => by positivity) gx gyx
    (fun _ _ hi hij => derivativeRatioDrops ha hc hd hda hi hij)
  have hprod := (div_lt_div_iff₀ (gx.trans gyx) gx).1 hh
  rw [div_mul_div_comm, lt_div_iff₀ (mul_pos gx fy), one_mul]
  linarith only [hprod, mul_comm (decay d x) (phase a c y),
    mul_comm (decay d y) (phase a c x)]

/-- State the sign test directly in the two observers' measured frequency ratios. -/
theorem redSpectralRecord {a c d x y : ℝ} (ha : 0 < a) (hc : 0 < c)
    (hd : 0 < d) (hda : d ≤ a) (hcirc : a^2+c^2=2*a)
    (hx : 0 < x) (hy : 0 < y) (hred : 1 < phase a c y / phase a c x) :
    1 < (decay d y / decay d x) * (phase a c x / phase a c y) := by
  have hpx : 0 < phase a c x := Real.arctan_pos.mpr (by positivity)
  have hlt := (lt_div_iff₀ hpx).1 hred
  rw [one_mul] at hlt
  have harg := Real.arctan_lt_arctan_iff.1 hlt
  have hcros := (div_lt_div_iff₀ (by positivity : 0 < 1+a*x)
    (by positivity : 0 < 1+a*y)).1 harg
  have hxy : c*x < c*y := by nlinarith only [hcros]
  exact sameEmitterOrder ha hc hd hda hcirc hx ((mul_lt_mul_iff_right₀ hc).1 hxy)

/-- For a completed native signal under any common expansion, the geometric
    ratio is 1/L. A value below one forces the timed ratio above one. -/
theorem geometricBelowForcesTimedAbove {a c d x y : ℝ}
    (ha : 0 < a) (hc : 0 < c) (hd : 0 < d) (hda : d ≤ a)
    (hcirc : a^2+c^2=2*a) (hx : 0 < x) (hy : 0 < y)
    (hgeom : 1 / (phase a c y / phase a c x) < 1) :
    1 < (decay d y / decay d x) * (phase a c x / phase a c y) := by
  have px : 0 < phase a c x := Real.arctan_pos.mpr (by positivity)
  have py : 0 < phase a c y := Real.arctan_pos.mpr (by positivity)
  have hred := (div_lt_iff₀ (div_pos py px)).1 hgeom
  rw [one_mul] at hred
  exact redSpectralRecord ha hc hd hda hcirc hx hy hred

assert_no_sorry geometricBelowForcesTimedAbove
assert_no_sorry stoppedMode
assert_no_sorry phaseDerivative
assert_no_sorry decayDerivative
assert_no_sorry derivativeRatioDrops
assert_no_sorry ratioFromOrigin
assert_no_sorry sameEmitterOrder
assert_no_sorry redSpectralRecord

end MamenasVisser.SpectralDuration
