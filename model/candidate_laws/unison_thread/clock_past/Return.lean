import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
A conditional radial no-return theorem. Work in a flat conformal chart
g = F⁻² η. The geometric inputs are the radial geodesic equation in chart
time and the restrictions of F to two straight null segments. Each segment
starts on a calibrated geodesic axis (F = 1, dF = 0) and ends at the point.
Both are parameterized by increasing radius, even the past-directed one.
Their endpoint derivatives are F_r + F_t and F_r − F_t. Geometric null
convergence gives f'' ≥ 0 on each via Ric(N,N) = 2 f'' / f. These geometric
identifications are inputs, not inferred here from an observer's signs.
-/

namespace Thread.ConformalReturn
open Set

/-- Data along one of the two null segments. The derivative at the origin
comes from both the clock calibration and the geodesic condition. -/
def AxisRay (r F d : ℝ) : Prop :=
  ∃ f : ℝ → ℝ, f 0 = 1 ∧ f r = F ∧ HasDerivAt f 0 0 ∧ HasDerivAt f d r ∧
    ContinuousOn f (Icc 0 r) ∧ DifferentiableOn ℝ f (Ioo 0 r) ∧
    DifferentiableOn ℝ (deriv f) (Ioo 0 r) ∧
    ∀ x ∈ Ioo 0 r, 0 ≤ deriv (deriv f) x

theorem end_slope {r F d : ℝ} (hr : 0 < r) (ray : AxisRay r F d) : 0 ≤ d := by
  obtain ⟨f, _, _, ha, hb, hc, hd, he, hf⟩ := ray
  have cv : ConvexOn ℝ (Icc 0 r) f := by
    apply convexOn_of_deriv2_nonneg (convex_Icc _ _) hc
    · rwa [interior_Icc]
    · rwa [interior_Icc]
    · rw [interior_Icc]
      exact hf
  have left : (0 : ℝ) ∈ Icc 0 r := ⟨le_rfl, hr.le⟩
  have right : r ∈ Icc 0 r := ⟨hr.le, le_rfl⟩
  exact (cv.le_slope_of_hasDerivAt left right hr ha).trans
    (cv.slope_le_of_hasDerivAt left right hr hb)

/-- v is radial coordinate velocity. w is the squared transverse speed.
The bound even allows the limiting unit total speed. -/
theorem radial_nonneg {r F fr ft v w : ℝ} (hr : 0 < r) (hF : 0 < F)
    (hw : 0 ≤ w) (speed : v ^ 2 + w ≤ 1)
    (plus : 0 ≤ fr + ft) (minus : 0 ≤ fr - ft) :
    0 ≤ (1 - (v ^ 2 + w)) * (fr + v * ft) / F + w / r := by
  have lo : 0 ≤ 1 + v := by nlinarith [sq_nonneg (v + 1)]
  have hi : 0 ≤ 1 - v := by nlinarith [sq_nonneg (v - 1)]
  have outward : 0 ≤ fr + v * ft := by
    nlinarith only [mul_nonneg lo plus, mul_nonneg hi minus]
  exact add_nonneg (div_nonneg (mul_nonneg (sub_nonneg.mpr speed) outward) hF.le)
    (div_nonneg hw hr.le)

/-- A continuous nonnegative radius with zero endpoints stays zero if it
is twice differentiable and convex wherever positive. No derivatives are
assumed at any zeros. A radius on the closed interval may be extended by
zero outside it for the continuity hypothesis. -/
theorem no_excursion {a b : ℝ} {r : ℝ → ℝ} (hc : Continuous r)
    (hn : ∀ t ∈ Icc a b, 0 ≤ r t) (ha : r a = 0) (hb : r b = 0)
    (inside : ∀ t ∈ Ioo a b, 0 < r t →
      DifferentiableAt ℝ r t ∧ DifferentiableAt ℝ (deriv r) t ∧
      0 ≤ deriv (deriv r) t) :
    ∀ t ∈ Icc a b, r t = 0 := by
  intro t ht
  by_contra bad
  let Z := {x : ℝ | r x = 0}
  have closed : IsClosed Z := isClosed_eq hc continuous_const
  have left : (Icc a t ∩ Z).Nonempty := ⟨a, ⟨le_rfl, ht.1⟩, ha⟩
  have right : (Icc t b ∩ Z).Nonempty := ⟨b, ⟨ht.2, le_rfl⟩, hb⟩
  obtain ⟨u, hu, hu'⟩ : ∃ u ∈ Icc a t ∩ Z, ∀ x ∈ Icc a t ∩ Z, x ≤ u :=
    (isCompact_Icc.inter_right closed).exists_isMaxOn left continuous_id.continuousOn
  obtain ⟨v, hv, hv'⟩ : ∃ v ∈ Icc t b ∩ Z, ∀ x ∈ Icc t b ∩ Z, v ≤ x :=
    (isCompact_Icc.inter_right closed).exists_isMinOn right continuous_id.continuousOn
  have localData : ∀ x ∈ Ioo u v,
      DifferentiableAt ℝ r x ∧ DifferentiableAt ℝ (deriv r) x ∧
      0 ≤ deriv (deriv r) x := by
    intro x hx
    have mid : x ∈ Ioo a b :=
      ⟨lt_of_le_of_lt hu.1.1 hx.1, lt_of_lt_of_le hx.2 hv.1.2⟩
    apply inside x mid
    apply lt_of_le_of_ne (hn x ⟨mid.1.le, mid.2.le⟩)
    intro zero
    rcases le_total x t with h | h
    · exact hx.1.not_ge (hu' x ⟨⟨mid.1.le, h⟩, zero.symm⟩)
    · exact hx.2.not_ge (hv' x ⟨⟨h, mid.2.le⟩, zero.symm⟩)
  have cv : ConvexOn ℝ (Icc u v) r := by
    apply convexOn_of_deriv2_nonneg (convex_Icc _ _) hc.continuousOn
    · rw [interior_Icc]
      exact fun x hx => (localData x hx).1.differentiableWithinAt
    · rw [interior_Icc]
      exact fun x hx => (localData x hx).2.1.differentiableWithinAt
    · rw [interior_Icc]
      exact fun x hx => (localData x hx).2.2
  have uv : u ≤ v := hu.1.2.trans hv.1.1
  have w := cv.le_max_of_mem_Icc ⟨le_rfl, uv⟩ ⟨uv, le_rfl⟩
    (show t ∈ Icc u v from ⟨hu.1.2, hv.1.1⟩)
  have hzu : r u = 0 := hu.2
  have hzv : r v = 0 := hv.2
  rw [hzu, hzv, max_self] at w
  exact bad (le_antisymm w (hn t ht))

/-- Apply on any closed time interval, for example [53,55]. Each positive
point needs both complete axis rays and the free radial equation there. -/
theorem no_free_return {a b : ℝ} {r : ℝ → ℝ} (hc : Continuous r)
    (hn : ∀ t ∈ Icc a b, 0 ≤ r t) (ha : r a = 0) (hb : r b = 0)
    (free : ∀ t ∈ Ioo a b, 0 < r t →
      DifferentiableAt ℝ r t ∧ DifferentiableAt ℝ (deriv r) t ∧
      ∃ F fr ft w : ℝ, 0 < F ∧ 0 ≤ w ∧ (deriv r t)^2 + w ≤ 1 ∧
        AxisRay (r t) F (fr + ft) ∧ AxisRay (r t) F (fr - ft) ∧
        deriv (deriv r) t =
          (1 - ((deriv r t)^2 + w)) * (fr + deriv r t * ft) / F + w / r t) :
    ∀ t ∈ Icc a b, r t = 0 := by
  apply no_excursion hc hn ha hb
  intro t ht hr
  obtain ⟨d, d', F, fr, ft, w, hF, hw, speed, p, m, eq⟩ := free t ht hr
  exact ⟨d, d', eq.symm ▸ radial_nonneg hr hF hw speed (end_slope hr p) (end_slope hr m)⟩

assert_no_sorry end_slope
assert_no_sorry radial_nonneg
assert_no_sorry no_excursion
assert_no_sorry no_free_return

end Thread.ConformalReturn
