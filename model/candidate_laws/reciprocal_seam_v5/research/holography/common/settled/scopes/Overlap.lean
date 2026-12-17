import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three overlapping round surveys on a static spherical chart.
    The input is the measured equality of nonpolar tangential norms.
    Three common cuts suffice to calibrate a pole. The pointwise metric
    result applies only where two calibrated surveys meet. -/
namespace V5Common.Overlap

noncomputable section

/-- The unnormalized Jensen gap at three ordered arguments. -/
def gap (a l m r : ℝ) : ℝ :=
  (r-m) * (1/(1+a*l)^2 - 1/(1+a*m)^2) +
  (m-l) * (1/(1+a*r)^2 - 1/(1+a*m)^2)

private theorem strict_support {u v : ℝ} (hu : 0 < u) (hv : 0 < v) (h : v ≠ u) :
    0 < 1/v^2 - 1/u^2 + 2*(v-u)/u^3 := by
  have eq : 1/v^2 - 1/u^2 + 2*(v-u)/u^3 = (v-u)^2*(u+2*v)/(u^3*v^2) := by
    field_simp
    ring
  rw [eq]
  have hp := sq_pos_of_ne_zero (sub_ne_zero.mpr h)
  positivity

theorem strict_jensen {a l m r : ℝ} (hl : l < m) (hr : m < r) (ha : a ≠ 0)
    (pl : 0 < 1+a*l) (pm : 0 < 1+a*m) (pr : 0 < 1+a*r) :
    0 < gap a l m r := by
  have dl : 1+a*l ≠ 1+a*m :=
    fun h => hl.ne (mul_left_cancel₀ ha (add_left_cancel h))
  have dr : 1+a*r ≠ 1+a*m :=
    fun h => hr.ne' (mul_left_cancel₀ ha (add_left_cancel h))
  have h := add_pos
    (mul_pos (sub_pos.mpr hr) (strict_support pm pl dl))
    (mul_pos (sub_pos.mpr hl) (strict_support pm pr dr))
  unfold gap
  convert h using 1
  ring

private theorem weak_jensen {a l m r : ℝ} (hl : l < m) (hr : m < r)
    (pl : 0 < 1+a*l) (pm : 0 < 1+a*m) (pr : 0 < 1+a*r) :
    0 ≤ gap a l m r := by
  by_cases ha : a = 0
  · simp [gap, ha]
  exact (strict_jensen hl hr ha pl pm pr).le

/-- The two coefficients stay positive after moving the middle survey
    to the other side of the affine relation in the squared radii. -/
def Sample (a b A B q z : ℝ) : Prop :=
  0 < 1+a*z ∧ 0 < 1+b*z ∧ A*(1/(1+a*z)^2) + B*(1/(1+b*z)^2) = q

theorem three_cuts {a b A B q l m r : ℝ} (hA : 0 < A) (hB : 0 < B)
    (hl : l < m) (hr : m < r) (L : Sample a b A B q l)
    (M : Sample a b A B q m) (R : Sample a b A B q r) : a = 0 ∧ b = 0 := by
  have eq : A * gap a l m r + B * gap b l m r = 0 := by
    unfold gap
    linear_combination (r-m) * L.2.2 - (r-l) * M.2.2 + (m-l) * R.2.2
  constructor
  · by_contra ha
    exact (add_pos_of_pos_of_nonneg
      (mul_pos hA (strict_jensen hl hr ha L.1 M.1 R.1))
      (mul_nonneg hB.le (weak_jensen hl hr L.2.1 M.2.1 R.2.1))).ne' eq
  · by_contra hb
    exact (add_pos_of_nonneg_of_pos
      (mul_nonneg hA.le (weak_jensen hl hr L.1 M.1 R.1))
      (mul_pos hB (strict_jensen hl hr hb L.2.1 M.2.1 R.2.1))).ne' eq

/-- x = R², t = x + x/s², y = |u|². The lapse squared f and radial
    coefficient B can differ between cuts, but are shared on each cut. -/
def Tilt (x t y f B : ℝ) : Prop :=
  y < t ∧ (1 + B*(y-x))/f = (t-x)/(t-y)^2

def Survey (x₁ x₂ x₃ t₁ t₂ t₃ y : ℝ) : Prop :=
  ∃ f B, 0 < f ∧ Tilt x₁ t₁ y f B ∧ Tilt x₂ t₂ y f B ∧ Tilt x₃ t₃ y f B

private theorem change_variable {x t c y f B : ℝ} (hc : y < c) (h : Tilt x t y f B) :
    0 < 1+(t-c)*(1/(c-y)) ∧
    (t-x)*(1/(1+(t-c)*(1/(c-y)))^2) = ((1+B*(y-x))/f)*(c-y)^2 := by
  have pc := sub_pos.mpr hc
  have pt := sub_pos.mpr h.1
  have eq : 1+(t-c)*(1/(c-y)) = (t-y)/(c-y) := by field_simp; ring
  rw [eq, h.2]
  refine ⟨div_pos pt pc, ?_⟩
  field_simp

theorem Survey.sample {x₁ x₂ x₃ t₁ t₂ t₃ y : ℝ}
    (s : Survey x₁ x₂ x₃ t₁ t₂ t₃ y) :
    Sample (t₁-t₂) (t₃-t₂) ((x₃-x₂)*(t₁-x₁)) ((x₂-x₁)*(t₃-x₃))
      ((x₃-x₁)*(t₂-x₂)) (1/(t₂-y)) := by
  obtain ⟨f,B,_,h₁,h₂,h₃⟩ := s
  obtain ⟨p₁,e₁⟩ := change_variable h₂.1 h₁
  obtain ⟨p₃,e₃⟩ := change_variable h₂.1 h₃
  have e₂ := (change_variable h₂.1 h₂).2
  simp only [sub_self, zero_mul, add_zero, one_pow, div_one, mul_one] at e₂
  refine ⟨p₁,p₃,?_⟩
  linear_combination (x₃-x₂) * e₁ + (x₂-x₁) * e₃ - (x₃-x₁) * e₂

theorem common_pole {x₁ x₂ x₃ t₁ t₂ t₃ l m r : ℝ}
    (x12 : x₁ < x₂) (x23 : x₂ < x₃) (d1 : x₁ < t₁) (d3 : x₃ < t₃)
    (hl : l < m) (hr : m < r) (L : Survey x₁ x₂ x₃ t₁ t₂ t₃ l)
    (M : Survey x₁ x₂ x₃ t₁ t₂ t₃ m) (R : Survey x₁ x₂ x₃ t₁ t₂ t₃ r) :
    t₁ = t₂ ∧ t₃ = t₂ := by
  have last := R.sample
  obtain ⟨_,_,_,_,h,_⟩ := R
  have pr := sub_pos.mpr h.1
  have mr : t₂-r < t₂-m := sub_lt_sub_left hr t₂
  have lm : t₂-m < t₂-l := sub_lt_sub_left hl t₂
  have poles := three_cuts (mul_pos (sub_pos.mpr x23) (sub_pos.mpr d1))
    (mul_pos (sub_pos.mpr x12) (sub_pos.mpr d3))
    (one_div_lt_one_div_of_lt (lt_trans pr mr) lm)
    (one_div_lt_one_div_of_lt pr mr) L.sample M.sample last
  exact ⟨sub_eq_zero.mp poles.1, sub_eq_zero.mp poles.2⟩

/-- Any two calibrated tilts at the same point determine the two entries.
    This makes no assertion at unsampled radii. -/
theorem metric {a b C y f B : ℝ} (hab : a < b) (pf : 0 < f)
    (u : Tilt a C y f B) (v : Tilt b C y f B) :
    f = C-y ∧ B = 1/(C-y) := by
  have h := sub_pos.mpr u.1
  have ha := (div_eq_div_iff pf.ne' (pow_ne_zero 2 h.ne')).mp u.2
  have hb := (div_eq_div_iff pf.ne' (pow_ne_zero 2 h.ne')).mp v.2
  have radial : B*(C-y)^2 = f := by
    apply mul_left_cancel₀ (sub_pos.mpr hab).ne'
    linear_combination ha - hb
  have lapse : f = C-y := by
    apply mul_left_cancel₀ h.ne'
    linear_combination -ha + (y-a) * radial
  refine ⟨lapse, (eq_div_iff h.ne').mpr ?_⟩
  rw [lapse] at radial
  apply mul_left_cancel₀ h.ne'
  linear_combination radial

/-- At a common pole C, differentiating (t-x)/(t-y)² in t gives
    -(C+y-2x)/(C-y)³. Cancel the common denominator from the linearized
    affine relation. Here u, v, w are the three pole variations. -/
def Linearized (a b c C u v w y : ℝ) : Prop :=
  (c-b)*(C+y-2*a)*u + (b-a)*(C+y-2*c)*w = (c-a)*(C+y-2*b)*v

/-- Two distinct linearized cuts already fix equality of the variations.
    No equality of the finite poles away from the reference is assumed. -/
theorem first_order {a b c C u v w l r : ℝ} (hab : a < b) (hbc : b < c) (h : l < r)
    (L : Linearized a b c C u v w l) (R : Linearized a b c C u v w r) :
    u = v ∧ w = v := by
  unfold Linearized at L R
  have base : (c-b)*u + (b-a)*w = (c-a)*v := by
    apply mul_left_cancel₀ (sub_pos.mpr h).ne'
    linear_combination R - L
  have ab := sub_pos.mpr hab
  have bc := sub_pos.mpr hbc
  have ac := sub_pos.mpr (lt_trans hab hbc)
  constructor
  · apply mul_left_cancel₀ (show 2*(c-a)*(c-b) ≠ 0 by positivity)
    linear_combination L - (C+l-2*c) * base
  · apply mul_left_cancel₀ (show 2*(c-a)*(b-a) ≠ 0 by positivity)
    linear_combination (C+l-2*a) * base - L

assert_no_sorry strict_jensen
assert_no_sorry common_pole
assert_no_sorry metric
assert_no_sorry first_order
#print axioms common_pole
#print axioms metric
#print axioms first_order

end
end V5Common.Overlap
