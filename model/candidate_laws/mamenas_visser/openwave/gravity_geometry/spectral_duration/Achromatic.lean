import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Two transitions sampled by the same stopped clock at each endpoint. -/
namespace MamenasVisser.Achromatic

noncomputable def angle (x v : ℝ) : ℝ := Real.arctan (v*x)
noncomputable def kernel (x v : ℝ) : ℝ := x/(1+(v*x)^2)
noncomputable def line (x t : ℝ) : ℝ := angle x (1+2*t) - angle x 1

private theorem kernel_pos {x : ℝ} (hx : 0 < x) (v : ℝ) : 0 < kernel x v := by
  unfold kernel
  positivity

private theorem angle_deriv (x v : ℝ) : HasDerivAt (angle x) (kernel x v) v := by
  convert (Real.hasDerivAt_arctan (v*x)).comp v ((hasDerivAt_id v).mul_const x) using 1
  simp [kernel, div_eq_mul_inv, mul_comm]

private theorem angle_lt {x u v : ℝ} (hx : 0 < x) (huv : u < v) :
    angle x u < angle x v := Real.arctan_lt_arctan_iff.mpr
      (mul_lt_mul_of_pos_right huv hx)

theorem line_pos {x t : ℝ} (hx : 0 < x) (ht : 0 < t) : 0 < line x t :=
  sub_pos.mpr (angle_lt hx (by linarith))

/-- Integrating the response kernel recovers the observed principal phase. -/
theorem line_integral (x t : ℝ) : (∫ v in (1:ℝ)..(1+2*t), kernel x v) = line x t := by
  apply intervalIntegral.integral_eq_sub_of_hasDerivAt (fun v _ => angle_deriv x v)
  have h : Continuous (kernel x) := by
    unfold kernel
    fun_prop (disch := intro; positivity)
  exact h.intervalIntegrable _ _

/-- Cancellation leaves the product xy(v-u)(v+u)(y-x)(y+x), which is positive. -/
theorem kernel_ratio_lt {x y u v : ℝ} (hx : 0 < x) (hxy : x < y)
    (hu : 0 < u) (huv : u < v) :
    kernel x u / kernel y u < kernel x v / kernel y v := by
  have hy := hx.trans hxy
  have hv := hu.trans huv
  rw [div_lt_div_iff₀ (kernel_pos hy u) (kernel_pos hy v)]
  unfold kernel
  rw [div_mul_div_comm, div_mul_div_comm, div_lt_div_iff₀ (by positivity) (by positivity)]
  have gap : 0 < x*y*(v-u)*(v+u)*(y-x)*(y+x) := by
    have := sub_pos.mpr huv
    have := sub_pos.mpr hxy
    positivity
  nlinarith only [gap]

private theorem slope {x y u v : ℝ} (hy : 0 < y) (huv : u < v) :
    ∃ k ∈ Set.Ioo u v, (angle x v - angle x u)/(angle y v - angle y u) =
      kernel x k / kernel y k := by
  obtain ⟨k,hk,e⟩ := exists_ratio_hasDerivAt_eq_ratio_slope (angle x) (kernel x) huv
    (fun a _ => (angle_deriv x a).continuousAt.continuousWithinAt)
    (fun a _ => angle_deriv x a) (angle y) (kernel y)
    (fun a _ => (angle_deriv y a).continuousAt.continuousWithinAt)
    (fun a _ => angle_deriv y a)
  refine ⟨k,hk,(div_eq_div_iff (sub_pos.mpr (angle_lt hy huv)).ne' (kernel_pos hy k).ne').2 ?_⟩
  linarith only [e, mul_comm (angle y v-angle y u) (kernel x k)]

/-- Cauchy's mean value theorem applied on adjacent subintervals orders the
    ratio of the integrated transitions strictly at distinct positive drives. -/
theorem line_ratio_lt {x y p q : ℝ} (hx : 0 < x) (hxy : x < y)
    (hp : 0 < p) (hpq : p < q) : line x p/line y p < line x q/line y q := by
  have hy := hx.trans hxy
  have ha : 1 < 1+2*p := by linarith
  have hb : 1+2*p < 1+2*q := by linarith
  obtain ⟨i,hi,hi'⟩ := slope (x := x) hy ha
  obtain ⟨j,hj,hj'⟩ := slope (x := x) hy hb
  have hk := kernel_ratio_lt hx hxy (lt_trans zero_lt_one hi.1) (hi.2.trans hj.1)
  rw [← hi', ← hj'] at hk
  have h := (div_lt_div_iff₀ (sub_pos.mpr (angle_lt hy ha))
    (sub_pos.mpr (angle_lt hy hb))).1 hk
  unfold line
  apply (div_lt_div_iff₀ (sub_pos.mpr (angle_lt hy ha))
    (sub_pos.mpr (angle_lt hy (ha.trans hb)))).2
  nlinarith only [h]

theorem completed_order {x y p q scale : ℝ} (hx : 0 < x) (hxy : x < y)
    (hp : 0 < p) (hpq : p < q) (hs : 0 < scale) :
    scale * (line x p/line x q) < scale * (line y p/line y q) := by
  have hy := hx.trans hxy
  have hq := hp.trans hpq
  apply mul_lt_mul_of_pos_left _ hs
  apply (div_lt_div_iff₀ (line_pos hx hq) (line_pos hy hq)).2
  have h := (div_lt_div_iff₀ (line_pos hy hp) (line_pos hy hq)).1
    (line_ratio_lt hx hxy hp hpq)
  linarith only [h,mul_comm (line x q) (line y p)]

/-- The reported stretch is any common positive multiplier times the ratio
    of the completed endpoint lines. Equality of the two stretches is
    equivalent to equality of their endpoint drive/reference ratios. -/
theorem completed_equal_iff {x y p q scale : ℝ}
    (hx : 0 < x) (hxy : x < y) (hp : 0 < p) (hq : 0 < q) (hs : 0 < scale) :
    scale * (line x p/line x q) = scale * (line y p/line y q) ↔ p=q := by
  constructor
  · intro h
    have hy := hx.trans hxy
    have raw := mul_left_cancel₀ hs.ne' h
    have prod := (div_eq_div_iff (line_pos hx hq).ne' (line_pos hy hq).ne').1 raw
    have equal : line x p/line y p = line x q/line y q := by
      apply (div_eq_div_iff (line_pos hy hp).ne' (line_pos hy hq).ne').2
      linarith only [prod,mul_comm (line y p) (line x q)]
    rcases lt_trichotomy p q with hl | he | hg
    · exact False.elim ((line_ratio_lt hx hxy hp hl).ne equal)
    · exact he
    · exact False.elim ((line_ratio_lt hx hxy hq hg).ne equal.symm)
  · rintro rfl
    simp [div_self (line_pos hx hp).ne', div_self (line_pos (hx.trans hxy) hp).ne']

/-- Link the half-angle observable x=a/c to the native stopped-mode phase
    for a=1-cos γ, c=sin γ. The identity on the circle suffices. -/
theorem native_phase {a c t : ℝ} (ha : 0 < a) (hc : 0 < c) (ht : 0 ≤ t)
    (circle : a^2+c^2=2*a) :
    line (a/c) t = Real.arctan (c*t/(1+a*t)) := by
  have hx : 0 < a/c := div_pos ha hc
  have base : 0 < 1+2*t := by positivity
  have h : ((1+2*t)*(a/c)) * (-(a/c)) < 1 :=
    lt_trans (mul_neg_of_pos_of_neg (mul_pos base hx) (neg_lt_zero.mpr hx)) zero_lt_one
  unfold line angle
  rw [one_mul, sub_eq_add_neg, ← Real.arctan_neg, Real.arctan_add h]
  congr 1
  have ha' : 0 < 1+a*t := by positivity
  have hd : 0 < 1-((1+2*t)*(a/c))*(-(a/c)) := by linarith
  apply (div_eq_div_iff hd.ne' ha'.ne').2
  field_simp [hc.ne']
  linear_combination -t*circle

/-- Positive-sine native transitions lie on the admissible coefficient circle
    and their measured coefficient ratio is the tangent of the half angle. -/
theorem trig_coefficients {γ : ℝ} (hs : 0 < Real.sin γ) :
    0 < 1-Real.cos γ ∧ (1-Real.cos γ)^2+(Real.sin γ)^2=2*(1-Real.cos γ) ∧
      (1-Real.cos γ)/Real.sin γ = Real.tan (γ/2) := by
  have circle := Real.sin_sq_add_cos_sq γ
  have hs2 := sq_pos_of_pos hs
  have hn : Real.cos γ ≠ -1 := by
    intro h
    rw [h] at circle
    nlinarith
  refine ⟨?_, by nlinarith only [circle], ?_⟩
  · have h : Real.cos γ ≠ 1 := by
      intro h
      rw [h] at circle
      nlinarith
    exact sub_pos.mpr (lt_of_le_of_ne (Real.cos_le_one γ) h)
  · apply (div_eq_iff hs.ne').2
    rw [Real.cos_eq_two_mul_tan_half_div_one_sub_tan_half_sq γ hn,
      Real.sin_eq_two_mul_tan_half_div_one_add_tan_half_sq]
    have hn' : 1 + Real.tan (γ/2)^2 ≠ 0 := by positivity
    field_simp
    ring

/-- Equality of the two observed fractional shifts, stated directly for the
    original native coefficients. The two transitions can be named in either order. -/
theorem native_achromatic_iff {a₁ c₁ a₂ c₂ p q scale : ℝ}
    (ha₁ : 0 < a₁) (hc₁ : 0 < c₁) (h₁ : a₁^2+c₁^2=2*a₁)
    (ha₂ : 0 < a₂) (hc₂ : 0 < c₂) (h₂ : a₂^2+c₂^2=2*a₂)
    (hd : a₁/c₁ ≠ a₂/c₂) (hp : 0 < p) (hq : 0 < q) (hs : 0 < scale) :
    scale * (Real.arctan (c₁*p/(1+a₁*p)) / Real.arctan (c₁*q/(1+a₁*q))) - 1 =
    scale * (Real.arctan (c₂*p/(1+a₂*p)) / Real.arctan (c₂*q/(1+a₂*q))) - 1 ↔ p=q := by
  rw [← native_phase ha₁ hc₁ hp.le h₁, ← native_phase ha₁ hc₁ hq.le h₁,
    ← native_phase ha₂ hc₂ hp.le h₂, ← native_phase ha₂ hc₂ hq.le h₂, sub_left_inj]
  rcases lt_or_gt_of_ne hd with h | h
  · exact completed_equal_iff (div_pos ha₁ hc₁) h hp hq hs
  · constructor
    · intro he
      exact (completed_equal_iff (div_pos ha₂ hc₂) h hp hq hs).1 he.symm
    · intro he
      exact ((completed_equal_iff (div_pos ha₂ hc₂) h hp hq hs).2 he).symm

assert_no_sorry line_integral
assert_no_sorry kernel_ratio_lt
assert_no_sorry line_ratio_lt
assert_no_sorry completed_order
assert_no_sorry completed_equal_iff
assert_no_sorry native_phase
assert_no_sorry trig_coefficients
assert_no_sorry native_achromatic_iff

end MamenasVisser.Achromatic
