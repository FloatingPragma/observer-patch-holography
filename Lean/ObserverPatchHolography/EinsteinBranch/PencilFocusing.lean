import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Focusing of pencils of light from one regular vertex

**What is read.** An observer at the vertex of a narrow pencil of light reads its width `F` at
stations along the ray. One normalized affine parameter places the stations, and the observer
obtains it from clock transfers along the ray. For two pencils through matched stations the
readings are the ratios of their widths.

**What is assumed.** The vertex is regular, `F 0 = 0`. The widths are positive between the vertex
and the last station. Each width obeys the focusing equation of geometric optics along the ray:
`F'' = -R F / 2` for a shear-free pencil, and `F'' = -(R + 2 σ²) F / 2` for an area radius with
squared shear `σ² ≥ 0`. Here `R` is the contraction of the Ricci curvature with the ray. The
equation, the regular vertex and the affine placement of the stations are supplied premises about
the effective geometry that observers reconstruct from their records.

**What follows.** Inequalities between three readings fix signs of `R` at two points of the ray.
If the ratio of two pencils falls and then rises, the order of their contractions reverses
(`ordered_contrast`). If the middle secant slope of one pencil lies below both neighbours, the
contraction is positive at one point and negative at a farther one (`ordered_signs`). With shear
the total focusing is positive at the first point and the contraction lies below `-2 σ²` at the
second (`ordered_total_and_negative_ricci`).
-/

namespace OPH.EinsteinBranch.PencilFocusing

open Set

/-- Mean value theorem on `[x, y]` for a function with a derivative at every point of the closed
interval. -/
private theorem slope_witness (f df : ℝ → ℝ) {x y : ℝ} (hxy : x < y)
    (hd : ∀ t ∈ Icc x y, HasDerivAt f (df t) t) :
    ∃ t ∈ Ioo x y, df t = (f y - f x) / (y - x) :=
  exists_hasDerivAt_eq_slope f df hxy
    (fun t ht => (hd t ht).continuousAt.continuousWithinAt)
    (fun t ht => hd t ⟨ht.1.le, ht.2.le⟩)

/-- Two shear-free pencils `F` and `H` leave one regular vertex and are positive up to the last
station `c`. If their ratio `F/H`, read at three matched stations `a < b < c`, falls from `a` to
`b` and rises from `b` to `c`, then the contraction `RF` exceeds `RH` at some `s` and is below it
at a farther `t`. -/
theorem ordered_contrast (F H dF dH RF RH : ℝ → ℝ) {a b c : ℝ}
    (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (vertexF : F 0 = 0) (vertexH : H 0 = 0)
    (positive : ∀ t, 0 < t → t ≤ c → 0 < F t ∧ 0 < H t)
    (firstF : ∀ t ∈ Icc 0 c, HasDerivAt F (dF t) t)
    (firstH : ∀ t ∈ Icc 0 c, HasDerivAt H (dH t) t)
    (opticsF : ∀ t ∈ Icc 0 c, HasDerivAt dF (-(RF t) * F t / 2) t)
    (opticsH : ∀ t ∈ Icc 0 c, HasDerivAt dH (-(RH t) * H t / 2) t)
    (falls : F b / H b < F a / H a) (rises : F b / H b < F c / H c) :
    ∃ s t : ℝ, 0 < s ∧ s < t ∧ t < c ∧ RH s < RF s ∧ RF t < RH t := by
  let W := fun t => H t * dF t - F t * dH t
  let dW := fun t => (RH t - RF t) * (F t * H t / 2)
  let ratio := fun t => F t / H t
  let slope := fun t => W t / H t ^ 2
  have hW (t : ℝ) (ht : t ∈ Icc 0 c) : HasDerivAt W (dW t) t := by
    have h := ((firstH t ht).mul (opticsF t ht)).sub ((firstF t ht).mul (opticsH t ht))
    convert h using 1
    dsimp [W, dW]
    ring
  have hRatio (t : ℝ) (hp : 0 < t) (hc : t ≤ c) : HasDerivAt ratio (slope t) t := by
    have ht : t ∈ Icc 0 c := ⟨hp.le, hc⟩
    have h := (firstF t ht).div (firstH t ht) (ne_of_gt (positive t hp hc).2)
    convert h using 1
    dsimp [ratio, slope, W]
    ring
  obtain ⟨x, hx, hxSlope⟩ := slope_witness ratio slope hab
    (fun t ht => hRatio t (lt_of_lt_of_le ha ht.1) (ht.2.trans hbc.le))
  obtain ⟨y, hy, hySlope⟩ := slope_witness ratio slope hbc
    (fun t ht => hRatio t (lt_of_lt_of_le (ha.trans hab) ht.1) ht.2)
  have hx0 := ha.trans hx.1
  have hxy := hx.2.trans hy.1
  have hxW : W x < 0 := by
    have h : slope x < 0 := hxSlope.trans_lt (div_neg_of_neg_of_pos (sub_neg.mpr falls) (sub_pos.mpr hab))
    simpa only [zero_mul] using (div_lt_iff₀ (sq_pos_of_pos (positive x hx0 (hx.2.trans hbc).le).2)).mp h
  have hyW : 0 < W y := by
    have h : 0 < slope y := by
      rw [hySlope]
      exact div_pos (sub_pos.mpr rises) (sub_pos.mpr hbc)
    exact (div_pos_iff_of_pos_right (sq_pos_of_pos (positive y (hx0.trans hxy) hy.2.le).2)).mp h
  have hzero : W 0 = 0 := by simp [W, vertexF, vertexH]
  obtain ⟨s, hs, hsW⟩ := slope_witness W dW hx0
    (fun t ht => hW t ⟨ht.1, ht.2.trans (hx.2.trans hbc).le⟩)
  obtain ⟨t, ht, htW⟩ := slope_witness W dW hxy
    (fun t ht => hW t ⟨hx0.le.trans ht.1, ht.2.trans hy.2.le⟩)
  have hsneg : dW s < 0 := by
    rw [hsW, hzero, sub_zero, sub_zero]
    exact div_neg_of_neg_of_pos hxW hx0
  have htpos : 0 < dW t := by
    rw [htW]
    exact div_pos (sub_pos.mpr (hxW.trans hyW)) (sub_pos.mpr hxy)
  have hsFH := positive s hs.1 (hs.2.trans (hx.2.trans hbc)).le
  have htFH := positive t (hx0.trans ht.1) (ht.2.trans hy.2).le
  have hsf : 0 < F s * H s / 2 := div_pos (mul_pos hsFH.1 hsFH.2) (by norm_num)
  have htf : 0 < F t * H t / 2 := div_pos (mul_pos htFH.1 htFH.2) (by norm_num)
  refine ⟨s, t, hs.1, hs.2.trans ht.1, ht.2.trans hy.2, ?_, ?_⟩
  · by_contra! h
    exact (not_lt_of_ge (mul_nonneg (sub_nonneg.mpr h) hsf.le)) hsneg
  · by_contra! h
    exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h) htf.le)) htpos

/-- Mean value theorem on a part `[x, y]` of the surveyed stretch `[0, stop]` of the ray. -/
private theorem secant_on_arc (f df : ℝ → ℝ) {x y stop : ℝ}
    (hx : 0 ≤ x) (hxy : x < y) (hy : y ≤ stop)
    (D : ∀ s ∈ Icc 0 stop, HasDerivAt f (df s) s) :
    ∃ z ∈ Ioo x y, df z = (f y - f x) / (y - x) :=
  exists_hasDerivAt_eq_slope f df hxy
    (fun s hs => (D s ⟨hx.trans hs.1, hs.2.trans hy⟩).continuousAt.continuousWithinAt)
    (fun s hs => D s ⟨hx.trans hs.1.le, hs.2.le.trans hy⟩)

/-- One shear-free pencil `F` leaves a regular vertex and is read at three stations `a < b < c`.
If the secant slope between `a` and `b` is below both the slope from the vertex to `a` and the
slope between `b` and `c`, then the contraction `R` is positive at some `s` and negative at a
farther `t`. No reference ray and no uniform grid of stations enters. -/
theorem ordered_signs (F dF R : ℝ → ℝ) {a b c : ℝ}
    (ha : 0 < a) (hab : a < b) (hbc : b < c) (vertex : F 0 = 0)
    (positive : ∀ z ∈ Ioo 0 c, 0 < F z)
    (first : ∀ z ∈ Icc 0 c, HasDerivAt F (dF z) z)
    (sachs : ∀ z ∈ Icc 0 c, HasDerivAt dF (-(R z) * F z / 2) z)
    (falls : (F b - F a) / (b - a) < F a / a)
    (rises : (F b - F a) / (b - a) < (F c - F b) / (c - b)) :
    ∃ s t : ℝ, 0 < s ∧ s < t ∧ t < c ∧ 0 < R s ∧ R t < 0 := by
  obtain ⟨x,hx,ex⟩ := secant_on_arc F dF (le_refl 0) ha (hab.trans hbc).le first
  obtain ⟨y,hy,ey⟩ := secant_on_arc F dF ha.le hab hbc.le first
  obtain ⟨z,hz,ez⟩ := secant_on_arc F dF (ha.trans hab).le hbc (le_refl c) first
  rw [vertex, sub_zero, sub_zero] at ex
  have down : dF y < dF x := by rwa [ey, ex]
  have up : dF y < dF z := by rwa [ey, ez]
  have xy := hx.2.trans hy.1
  have yz := hy.2.trans hz.1
  obtain ⟨s,hs,es⟩ := secant_on_arc dF (fun z => -(R z)*F z/2) hx.1.le xy (hy.2.trans hbc).le sachs
  obtain ⟨t,ht,et⟩ := secant_on_arc dF (fun z => -(R z)*F z/2) (ha.trans hy.1).le yz hz.2.le sachs
  have hsF := positive s ⟨hx.1.trans hs.1, hs.2.trans (hy.2.trans hbc)⟩
  have htF := positive t ⟨ha.trans (hy.1.trans ht.1), ht.2.trans hz.2⟩
  have negative := es.trans_lt (div_neg_of_neg_of_pos (sub_neg.mpr down) (sub_pos.mpr xy))
  have positive' := (div_pos (sub_pos.mpr up) (sub_pos.mpr yz)).trans_eq et.symm
  refine ⟨s,t,hx.1.trans hs.1,hs.2.trans ht.1,ht.2.trans hz.2,?_,?_⟩
  · by_contra! h
    exact (not_lt_of_ge (div_nonneg (mul_nonneg (neg_nonneg.mpr h) hsF.le) (by norm_num))) negative
  · by_contra! h
    exact (not_lt_of_ge (div_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr h) htF.le) (by norm_num))) positive'

/-- The same three readings for the area radius `F` of a twist-free family with squared shear
`shearSq ≥ 0`. The total focusing `R + 2 shearSq` is positive at some `s`, and at a farther `t`
the contraction `R` is below `-2 shearSq` and negative. -/
theorem ordered_total_and_negative_ricci (F dF R shearSq : ℝ → ℝ) {a b c : ℝ}
    (ha : 0 < a) (hab : a < b) (hbc : b < c) (vertex : F 0 = 0)
    (positive : ∀ z ∈ Ioo 0 c, 0 < F z)
    (shearNonneg : ∀ z ∈ Ioo 0 c, 0 ≤ shearSq z)
    (first : ∀ z ∈ Icc 0 c, HasDerivAt F (dF z) z)
    (sachs : ∀ z ∈ Icc 0 c, HasDerivAt dF (-(R z + 2*shearSq z)*F z/2) z)
    (falls : (F b - F a) / (b - a) < F a / a)
    (rises : (F b - F a) / (b - a) < (F c - F b) / (c - b)) :
    ∃ s t : ℝ, 0 < s ∧ s < t ∧ t < c ∧
      0 < R s + 2*shearSq s ∧ R t < -(2*shearSq t) ∧ R t < 0 := by
  obtain ⟨s,t,hs,hst,ht,early,late⟩ :=
    ordered_signs F dF (fun z => R z + 2*shearSq z) ha hab hbc vertex positive first sachs falls rises
  change R t + 2*shearSq t < 0 at late
  have htSq := shearNonneg t ⟨hs.trans hst, ht⟩
  exact ⟨s,t,hs,hst,ht,early,by linarith,by linarith⟩

assert_no_sorry ordered_contrast
assert_no_sorry ordered_signs
assert_no_sorry ordered_total_and_negative_ricci

#print axioms ordered_contrast
#print axioms ordered_signs
#print axioms ordered_total_and_negative_ricci

end OPH.EinsteinBranch.PencilFocusing
